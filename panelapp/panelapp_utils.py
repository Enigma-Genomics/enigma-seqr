from collections import defaultdict

import requests
from django.utils import timezone
from tenacity import retry, wait_exponential, stop_after_attempt, retry_if_exception_type
from urllib3.exceptions import MaxRetryError

from seqr.models import LocusList as SeqrLocusList, LocusListGene as SeqrLocusListGene
from seqr.utils.logging_utils import SeqrLogger

logger = SeqrLogger(__name__)

REQUEST_TIMEOUT_S = 300


class TransientPanelError(Exception):
    def __init__(self, message, retry_after=None):
        super().__init__(message)
        self.retry_after = int(retry_after) if retry_after and retry_after.isdecimal() else 0


def _wait_for_panel(retry_state):
    delay = wait_exponential(multiplier=1, min=4, max=60)(retry_state)
    return max(delay, min(120, getattr(retry_state.outcome.exception(), 'retry_after', 0)))


@retry(
    retry=retry_if_exception_type((
        MaxRetryError, TransientPanelError, requests.ConnectionError, requests.Timeout,
        requests.exceptions.ChunkedEncodingError, requests.exceptions.JSONDecodeError,
    )),
    wait=_wait_for_panel,
    stop=stop_after_attempt(5),
)
def _get_page(url):
    response = requests.get(url, timeout=REQUEST_TIMEOUT_S)
    if response.status_code == 429 or 500 <= response.status_code < 600:
        raise TransientPanelError(f'PanelApp returned HTTP {response.status_code}', response.headers.get('Retry-After'))
    response.raise_for_status()
    page = response.json()
    if not isinstance(page, dict) or not isinstance(page.get('results'), list):
        raise TransientPanelError('Invalid PanelApp page')
    return page


def _panel_gene_id(gene):
    releases = (gene.get('gene_data') or {}).get('ensembl_genes')
    if not isinstance(releases, dict):
        return None
    # Preserve existing UK mappings when a later release remaps a gene.
    # Providers without release 90 must supply an unambiguous stable ID.
    legacy = ((releases.get('GRch38') or {}).get('90') or {}).get('ensembl_id')
    if legacy:
        return legacy
    ids = {
        data['ensembl_id']
        for build in ('GRch38', 'GRCh38')
        for data in (releases.get(build) or {}).values()
        if isinstance(data, dict) and data.get('ensembl_id')
    }
    if len(ids) > 1:
        raise ValueError('Conflicting GRCh38 Ensembl IDs across panel releases')
    return next(iter(ids), None)


# Verified against GENCODE v39 metadata.HGNC transcripts and GRCh38 loci.
# A symbol or an overlapping gene alone cannot identify a replacement ID.
_GENCODE_39_PANEL_IDS = {
    ("ENSG00000291237", "HGNC:11180", "SOD2"): "ENSG00000112096",
    ("ENSG00000310517", "HGNC:1515", "CAST"): "ENSG00000153113",
    ("ENSG00000290292", "HGNC:20164", "HOMEZ"): "ENSG00000215271",
}


def _reference_gene_id(gene, reference):
    gene_id = _panel_gene_id(gene)
    if not gene_id or gene_id in reference:
        return gene_id
    data = gene.get("gene_data") or {}
    key = gene_id, data.get("hgnc_id"), data.get("gene_symbol")
    replacement = _GENCODE_39_PANEL_IDS.get(key)
    if replacement and replacement in reference:
        from reference_data.models import GeneInfo
        if GeneInfo.CURRENT_VERSION == "39":
            return replacement
    return gene_id


def get_valid_panel_genes(panel_app_id, panel, panels_api_url, gene_ids_to_gene):
    # Superpanels may include records from component panels. Never reuse a
    # partial component list or mutate another panel's records while parsing.
    genes = _get_all_genes(panel_app_id, f'{panels_api_url}/{panel_app_id}/genes', defaultdict(list))
    valid_panel_genes = {}
    unknown_ids = set()
    missing = 0
    for gene in genes[panel_app_id]:
        gene_id = _reference_gene_id(gene, gene_ids_to_gene)
        if not gene_id:
            missing += 1
        elif gene_id not in gene_ids_to_gene:
            unknown_ids.add(gene_id)
        else:
            if gene_id in valid_panel_genes and _panel_gene_id(valid_panel_genes[gene_id]) != _panel_gene_id(gene):
                raise ValueError("Multiple PanelApp IDs map to the same reference gene")
            valid_panel_genes[gene_id] = gene

    if missing:
        logger.warning(f'Panel {panel_app_id}: {missing} records missing a GRCh38 Ensembl ID', user=None)
    if unknown_ids:
        logger.warning('Genes found in panel {} but not in reference data, ignoring genes {}'
                       .format(panel_app_id, sorted(unknown_ids)), user=None)
    if panel['stats']['number_of_genes'] and not valid_panel_genes:
        raise ValueError('No panel genes matched the reference')
    return valid_panel_genes


def update_locus_list_genes_bulk(seqr_locus_list, panel_genes_by_id):
    logger.info('Bulk updating genes for list {}'.format(seqr_locus_list), user=None)
    SeqrLocusList.bulk_delete(user=None, queryset=seqr_locus_list.locuslistgene_set.all())
    current_time = timezone.now()

    locuslistgenes = {
        gene_id: SeqrLocusListGene(
            locus_list=seqr_locus_list,
            gene_id=gene_id,
            created_date=current_time,
            guid='LL%05d_%s' % (seqr_locus_list.id, gene_id)
        ) for gene_id in panel_genes_by_id
    }
    created_locuslistgenes = SeqrLocusListGene.objects.bulk_create(locuslistgenes.values(), batch_size=1000)
    created_locuslistgenes_by_id = {lg.gene_id: lg for lg in created_locuslistgenes}

    return [
        _parse_pa_locus_list_gene(created_locuslistgenes_by_id[gene_id], panel_gene)
        for gene_id, panel_gene in panel_genes_by_id.items()
    ]


def _parse_pa_locus_list_gene(seqr_locus_list_gene, panel_gene_json):
    return dict(
        seqr_locus_list_gene=seqr_locus_list_gene,
        confidence_level=panel_gene_json.get('confidence_level'),
        biotype=panel_gene_json.get('biotype') or None,
        penetrance=panel_gene_json.get('penetrance') or None,
        mode_of_pathogenicity=panel_gene_json.get('mode_of_pathogenicity') or None,
        mode_of_inheritance=panel_gene_json.get('mode_of_inheritance') or None,
    )


def get_updated_panels(panels_url, existing_list_versions):
    resp_json = _get_page(panels_url)
    for result in resp_json.get('results', []):
        current_version = existing_list_versions.get(result.get('id'))
        if result.get('version') != current_version and result.get('stats', {}).get('number_of_genes', 0) > 0:
            yield result

    next_page = resp_json.get('next', None)
    if next_page:
        yield from get_updated_panels(next_page, existing_list_versions)


def _get_all_genes(panel_app_id: int, genes_url: str, results_by_panel_id: dict):
    resp_json = _get_page(genes_url)
    for result in resp_json.get('results', []):
        panel_id = result.get('panel', {}).get('id')
        if panel_id:
            results_by_panel_id[panel_id].append(result)
        if panel_app_id != panel_id:
            results_by_panel_id[panel_app_id].append(result)

    next_page = resp_json.get('next', None)
    if next_page is None:
        return results_by_panel_id
    else:
        return _get_all_genes(panel_app_id, next_page, results_by_panel_id)


def panel_description(panel_app_id, panel, source):
    disease_groups = [d for d in [panel['disease_group'], panel['disease_sub_group']] if d]

    return 'PanelApp_{source}_{panel_app_id}_{version}{disease_groups}'.format(
        panel_app_id=panel_app_id,
        source=source,
        version=panel['version'],
        disease_groups='_{}'.format(';'.join(disease_groups)) if disease_groups else '',
    )

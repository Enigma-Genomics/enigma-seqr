from bisect import bisect_left
from collections import defaultdict
from functools import lru_cache
import hashlib
import logging
import os
import re
import requests
from requests.adapters import HTTPAdapter
from requests.exceptions import HTTPError
import time
from typing import Literal, Union
from urllib3.util.retry import Retry

from django.db.models import Max
from django.core.management.base import BaseCommand, CommandError

from clickhouse_search.models.search_models import (
    EntriesGRCh37SnvIndel,
    EntriesSnvIndel,
    VariantDetailsGRCh37SnvIndel,
    VariantDetailsSnvIndel,
)
from reference_data.models import DataVersions
from reference_data.models import GENOME_VERSION_GRCh37, GENOME_VERSION_GRCh38
from seqr.utils.communication_utils import safe_post_to_slack
from settings import (
    CLINGEN_ALLELE_REGISTRY_LOGIN,
    CLINGEN_ALLELE_REGISTRY_PASSWORD,
    SEQR_SLACK_DATA_ALERTS_NOTIFICATION_CHANNEL,
)

logger = logging.getLogger(__name__)

ALLELE_REGISTRY_GNOMAD_IDS = {
    GENOME_VERSION_GRCh37: "gnomAD_2",
    GENOME_VERSION_GRCh38: "gnomAD_4",
}
ALLELE_REGISTRY_HEADERS = {
    GENOME_VERSION_GRCh37: [
        "##fileformat=VCFv4.2",
        "##contig=<ID=1,length=249250621,assembly=GRCh37>",
        "##contig=<ID=2,length=243199373,assembly=GRCh37>",
        "##contig=<ID=3,length=198022430,assembly=GRCh37>",
        "##contig=<ID=4,length=191154276,assembly=GRCh37>",
        "##contig=<ID=5,length=180915260,assembly=GRCh37>",
        "##contig=<ID=6,length=171115067,assembly=GRCh37>",
        "##contig=<ID=7,length=159138663,assembly=GRCh37>",
        "##contig=<ID=8,length=146364022,assembly=GRCh37>",
        "##contig=<ID=9,length=141213431,assembly=GRCh37>",
        "##contig=<ID=10,length=135534747,assembly=GRCh37>",
        "##contig=<ID=11,length=135006516,assembly=GRCh37>",
        "##contig=<ID=12,length=133851895,assembly=GRCh37>",
        "##contig=<ID=13,length=115169878,assembly=GRCh37>",
        "##contig=<ID=14,length=107349540,assembly=GRCh37>",
        "##contig=<ID=15,length=102531392,assembly=GRCh37>",
        "##contig=<ID=16,length=90354753,assembly=GRCh37>",
        "##contig=<ID=17,length=81195210,assembly=GRCh37>",
        "##contig=<ID=18,length=78077248,assembly=GRCh37>",
        "##contig=<ID=19,length=59128983,assembly=GRCh37>",
        "##contig=<ID=20,length=63025520,assembly=GRCh37>",
        "##contig=<ID=21,length=48129895,assembly=GRCh37>",
        "##contig=<ID=22,length=51304566,assembly=GRCh37>",
        "##contig=<ID=X,length=155270560,assembly=GRCh37>",
        "##contig=<ID=Y,length=59373566,assembly=GRCh37>",
        "##contig=<ID=MT,length=16569,assembly=GRCh37>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ],
    GENOME_VERSION_GRCh38: [
        "##fileformat=VCFv4.2",
        "##contig=<ID=1,length=248956422,assembly=GRCh38>",
        "##contig=<ID=2,length=242193529,assembly=GRCh38>",
        "##contig=<ID=3,length=198295559,assembly=GRCh38>",
        "##contig=<ID=4,length=190214555,assembly=GRCh38>",
        "##contig=<ID=5,length=181538259,assembly=GRCh38>",
        "##contig=<ID=6,length=170805979,assembly=GRCh38>",
        "##contig=<ID=7,length=159345973,assembly=GRCh38>",
        "##contig=<ID=8,length=145138636,assembly=GRCh38>",
        "##contig=<ID=9,length=138394717,assembly=GRCh38>",
        "##contig=<ID=10,length=133797422,assembly=GRCh38>",
        "##contig=<ID=11,length=135086622,assembly=GRCh38>",
        "##contig=<ID=12,length=133275309,assembly=GRCh38>",
        "##contig=<ID=13,length=114364328,assembly=GRCh38>",
        "##contig=<ID=14,length=107043718,assembly=GRCh38>",
        "##contig=<ID=15,length=101991189,assembly=GRCh38>",
        "##contig=<ID=16,length=90338345,assembly=GRCh38>",
        "##contig=<ID=17,length=83257441,assembly=GRCh38>",
        "##contig=<ID=18,length=80373285,assembly=GRCh38>",
        "##contig=<ID=19,length=58617616,assembly=GRCh38>",
        "##contig=<ID=20,length=64444167,assembly=GRCh38>",
        "##contig=<ID=21,length=46709983,assembly=GRCh38>",
        "##contig=<ID=22,length=50818468,assembly=GRCh38>",
        "##contig=<ID=X,length=156040895,assembly=GRCh38>",
        "##contig=<ID=Y,length=57227415,assembly=GRCh38>",
        "##contig=<ID=M,length=16569,assembly=GRCh38>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ],
}
ALLELE_REGISTRY_URL = "https://reg.genome.network/alleles?file=vcf&fields=none+@id+genomicAlleles+externalRecords.{}.id"
HTTP_REQUEST_TIMEOUT_S = 420
VCF_DEFAULT_VALUE = "."


def requests_retry_session():
    s = requests.Session()
    retries = Retry(
        total=5,
        backoff_factor=1,
        status_forcelist=[500, 502, 503, 504],
        allowed_methods={"GET", "PUT"},
    )
    s.mount("http://", HTTPAdapter(max_retries=retries))
    s.mount("https://", HTTPAdapter(max_retries=retries))
    return s


def build_url(
    genome_version: Literal[GENOME_VERSION_GRCh37, GENOME_VERSION_GRCh38],
) -> str:
    login = CLINGEN_ALLELE_REGISTRY_LOGIN
    password = CLINGEN_ALLELE_REGISTRY_PASSWORD
    base_url = ALLELE_REGISTRY_URL.format(ALLELE_REGISTRY_GNOMAD_IDS[genome_version])

    # Adapted from https://reg.clinicalgenome.org/doc/scripts/request_with_payload.py
    identity = hashlib.sha1(f"{login}{password}".encode("utf-8")).hexdigest()  # nosec
    gb_time = str(int(time.time()))
    token = hashlib.sha1(f"{base_url}{identity}{gb_time}".encode("utf-8")).hexdigest()  # nosec
    return f"{base_url}&gbLogin={login}&gbTime={gb_time}&gbToken={token}"


def _allele_key(chrom, start, ref, alt):
    """Represent both VCF and registry alleles as a zero-based edit."""
    chrom = chrom.removeprefix("chr")
    if chrom == "MT":
        chrom = "M"
    # Remove VCF padding without moving an edit through a repeat.
    prefix = 0
    while prefix < min(len(ref), len(alt)) and ref[prefix] == alt[prefix]:
        prefix += 1
    ref, alt = ref[prefix:], alt[prefix:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return chrom, start + prefix, ref, alt


def _vcf_key(variant_id):
    chrom, pos, ref, alt = variant_id.split("-")
    return _allele_key(chrom, int(pos) - 1, ref, alt)


# Limit reference I/O for malformed records and very long repeats. Distance
# only selects candidates. Both edits must produce the same alternate sequence.
MAX_SHIFT = 1024


@lru_cache(maxsize=2)
def _reference_reader(version):
    """Optional pinned, uncompressed GCS FASTA. Read only the required windows."""
    prefix = f"CLINGEN_GRCH{version}_"
    url = os.environ.get(prefix + "FASTA_URL")
    if not url:
        return None
    generation = os.environ[prefix + "FASTA_GENERATION"]
    checksum = os.environ[prefix + "FAI_SHA256"]
    if not url.startswith("https://storage.googleapis.com/") or not generation.isdecimal():
        raise CommandError("Invalid ClinGen reference configuration")
    session = requests_retry_session()

    @lru_cache(maxsize=1)
    def index():
        response = session.get(url + ".fai", timeout=30, allow_redirects=False)
        if response.status_code != 200 or hashlib.sha256(response.content).hexdigest() != checksum:
            raise CommandError("ClinGen reference index verification failed")
        rows = (line.split() for line in response.text.splitlines())
        return {row[0]: tuple(map(int, row[1:5])) for row in rows}

    def read(chrom, start, end):
        entry = index().get("chr" + chrom) or index().get(chrom)
        if not entry or not 0 <= start < end <= entry[0]:
            return None
        _, offset, bases, width = entry

        def byte_offset(pos):
            line, column = divmod(pos, bases)
            return offset + line * width + column

        interval = f"{byte_offset(start)}-{byte_offset(end - 1)}"
        with session.get(
            url, params={"generation": generation}, headers={"Range": f"bytes={interval}"},
            timeout=30, allow_redirects=False, stream=True,
        ) as response:
            if (
                response.status_code != 206 or response.headers.get("x-goog-generation") != generation
                or not response.headers.get("Content-Range", "").startswith(f"bytes {interval}/")
            ):
                raise CommandError("ClinGen reference range verification failed")
            seq = "".join(response.content.decode("ascii").split()).upper()
            if len(seq) != end - start:
                raise CommandError("Incomplete ClinGen reference window")
            return seq

    return read


def _shifted_matches(key, indels, read):
    """Check right-shifted registry edits against original, anchored VCF rows."""
    chrom, start, ref, alt = key
    if bool(ref) == bool(alt) or not re.fullmatch("[ACGT]+", ref or alt):
        return
    group = indels.get((chrom, len(ref), len(alt)), [])
    first = bisect_left(group, (start - MAX_SHIFT,))
    last = bisect_left(group, (start,))
    for left, variant_id in group[first:last]:
        _, _, deleted, inserted = _vcf_key(variant_id)
        motif = deleted or inserted
        shift = (start - left) % len(motif)
        if motif[shift:] + motif[:shift] != (ref or alt):
            continue
        _, pos, original_ref, original_alt = variant_id.split("-")
        begin = int(pos) - 1
        end = max(begin + len(original_ref), start + len(ref))
        if end - begin > MAX_SHIFT * 2 or not re.fullmatch("[ACGT]+", original_ref + original_alt):
            continue
        sequence = read(chrom, begin, end)
        if not sequence or not re.fullmatch("[ACGT]+", sequence):
            continue
        offset = start - begin
        if not sequence.startswith(original_ref) or sequence[offset:offset + len(ref)] != ref:
            continue
        vcf_result = original_alt + sequence[len(original_ref):]
        registry_result = sequence[:offset] + alt + sequence[offset + len(ref):]
        if vcf_result == registry_result:
            yield variant_id


def _registry_matches(record, genome_version, submitted, indels=None, read=None):
    matches = set()
    for genome in record.get("genomicAlleles") or []:
        if genome.get("referenceGenome") != f"GRCh{genome_version}":
            continue
        coords = genome.get("coordinates") or []
        if len(coords) != 1 or not genome.get("chromosome"):
            continue
        coord = coords[0]
        start, end = coord.get("start"), coord.get("end")
        ref, alt = coord.get("referenceAllele"), coord.get("allele")
        if not isinstance(ref, str) or not isinstance(alt, str) or ref == alt:
            continue
        if not isinstance(start, int) or start < 0 or end != start + len(ref):
            continue
        key = _allele_key(genome["chromosome"], start, ref, alt)
        matches.update(submitted.get(key, ()))
        if read and indels:
            matches.update(_shifted_matches(key, indels, read))
        # Preserve assembly-specific gnomAD matches for repeat-shifted indels.
        if not ref or not alt:
            external = record.get("externalRecords") or {}
            for entry in external.get(ALLELE_REGISTRY_GNOMAD_IDS[genome_version]) or []:
                variant_id = entry.get("id")
                if not isinstance(variant_id, str) or not re.fullmatch(
                    r"(?:chr)?(?:[0-9]+|X|Y|MT?)-[1-9][0-9]*-[ACGT]+-[ACGT]+", variant_id,
                ):
                    continue
                external_key = _vcf_key(variant_id)
                if external_key[0] == key[0] and len(external_key[2]) - len(external_key[3]) == len(ref) - len(alt):
                    matches.update(submitted.get(external_key, ()))
    return matches


def handle_api_response(
    genome_version: Literal[GENOME_VERSION_GRCh37, GENOME_VERSION_GRCh38],
    response: requests.Response,
    variants: Union[list[VariantDetailsGRCh37SnvIndel], list[VariantDetailsSnvIndel]],
) -> dict[str, str]:
    if not response.ok:
        raise HTTPError(f"Unexpected AR response code: {response.status_code}")
    response_json = response.json()
    if isinstance(response_json, dict) and "errorType" in response_json:
        raise HTTPError(f"Allele Registry error: {response_json['errorType']}")
    elif not isinstance(response_json, list):
        raise HTTPError(f"Unexpected AR response type: {type(response_json)}")

    if len(response_json) != len(variants):
        raise HTTPError(f"Registry returned {len(response_json)} responses for {len(variants)} variants")

    submitted = defaultdict(set)
    for variant in variants:
        submitted[_vcf_key(variant.variant_id)].add(variant.variant_id)

    read = _reference_reader(genome_version)
    indels = defaultdict(list)
    if read:
        for (chrom, start, ref, alt), ids in submitted.items():
            if bool(ref) != bool(alt):
                indels[chrom, len(ref), len(alt)].extend((start, vid) for vid in ids)
        for group in indels.values():
            group.sort()

    candidates = defaultdict(set)
    errors = 0
    for record in response_json:
        if not isinstance(record, dict) or "errorType" in record:
            errors += 1
            continue
        caid = str(record.get("@id")).rsplit("/", 1)[-1]
        if not re.fullmatch(r"CA[0-9]+", caid):
            errors += 1
            continue
        matches = _registry_matches(record, genome_version, submitted, indels, read)
        if len(matches) == 1:
            candidates[next(iter(matches))].add(caid)

    # Never pair by response order or let a later CAID overwrite a conflict.
    mapped = {key: next(iter(ids)) for key, ids in candidates.items() if len(ids) == 1}
    logger.info(f"Matched CAIDs to {len(mapped)} of {len(variants)} submitted variants")
    if errors or len(mapped) != len(variants):
        logger.warning(
            f"Registry errors: {errors}, unmatched variants: {len(variants) - len(mapped)}"
        )
    return mapped


def register_caids(
    genome_version: Literal[GENOME_VERSION_GRCh37, GENOME_VERSION_GRCh38],
    variants: Union[list[VariantDetailsGRCh37SnvIndel], list[VariantDetailsSnvIndel]],
) -> tuple[int, Union[list[VariantDetailsGRCh37SnvIndel], list[VariantDetailsSnvIndel]]]:
    rows = list(ALLELE_REGISTRY_HEADERS[genome_version]) # NB: new copy of the list
    for variant in variants:
        chrom, pos, ref, alt = variant.variant_id.split("-")
        chrom = chrom.replace(
            "chr", ""
        )  # NB: The Allele Registry does not accept contigs prefixed with 'chr', even for GRCh38
        rows.append(
            "\t".join(
                [
                    chrom,
                    pos,
                    VCF_DEFAULT_VALUE,
                    ref,
                    alt,
                    VCF_DEFAULT_VALUE,
                    VCF_DEFAULT_VALUE,
                    VCF_DEFAULT_VALUE,
                ]
            )
        )
    data = "\n".join(rows) + "\n"
    s = requests_retry_session()
    res = s.put(
        url=build_url(genome_version),
        data=data,
        timeout=HTTP_REQUEST_TIMEOUT_S,
    )
    mapped_variants = handle_api_response(genome_version, res, variants)
    max_key_id = -1
    update_variants = []
    for variant in variants:
        caid = mapped_variants.get(variant.variant_id)
        if caid:
            variant.caid = caid
            update_variants.append(variant)
        max_key_id = max(max_key_id, variant.key_id)
    return max_key_id, update_variants

def join_series(model: Union[VariantDetailsSnvIndel, VariantDetailsGRCh37SnvIndel], min_: int, max_: int):
    table = model._meta.db_table
    query = f"""
        SELECT vd.*
        FROM generate_series(%s, %s) AS gs
        INNER JOIN `{table}` vd
            ON toUInt32(gs.generate_series) = vd.key
    """  # nosec

    return model.objects.raw(query, [min_, max_])


class Command(BaseCommand):
    help = "Register newly loaded seqr variants with the Clingen Allele Registry"
    batch_size = 10_000

    def add_arguments(self, parser):
        parser.add_argument(
            "--batch-size",
            type=int,
            default=self.batch_size,
            help="Number of variants to process per batch",
        )

        parser.add_argument(
            "--retry-missing", nargs=3, type=int, metavar=("BUILD", "FIRST_KEY", "LAST_KEY"),
            help="Preview missing CAIDs within a previously processed inclusive range (build 37 or 38)",
        )
        parser.add_argument(
            "--apply-retry", action="store_true",
            help="Submit previously processed missing variants and save unambiguous matches",
        )

    @staticmethod
    def _retry_missing(build, first_key, last_key, batch_size, apply):
        models = {GENOME_VERSION_GRCh37: VariantDetailsGRCh37SnvIndel, GENOME_VERSION_GRCh38: VariantDetailsSnvIndel}
        version = str(build)
        if version not in models or not 1 <= first_key <= last_key <= 2**32 - 1:
            raise CommandError("Expected build 37 or 38 and a valid inclusive key range")
        checkpoint = DataVersions.objects.filter(data_model_name=f"{version}/ClingenAlleleRegistry").first()
        if not checkpoint or last_key > int(checkpoint.version):
            raise CommandError("Retry range must be entirely behind the completed checkpoint")
        model = models[version]
        missing = matched = 0
        for start in range(first_key, last_key + 1, batch_size):
            end = min(start + batch_size - 1, last_key)
            batch = [v for v in join_series(model, start, end) if not v.caid]
            missing += len(batch)
            if batch and apply:
                _, updates = register_caids(version, batch)
                if updates:
                    model.objects.using("clickhouse_write").bulk_update(updates, ["caid"])
                    matched += len(updates)
        logger.info(f"GRCh{version} retry: {missing} missing, {matched} matched, preview={not apply}")

    def handle(self, *args, **options):
        batch_size = options["batch_size"]
        if batch_size < 1:
            raise CommandError("Batch size must be positive")
        if options.get("retry_missing"):
            return self._retry_missing(*options["retry_missing"], batch_size, options["apply_retry"])
        if options.get("apply_retry"):
            raise CommandError("--apply-retry requires --retry-missing")
        for genome_version, variant_details_model, entries_model in [
            (GENOME_VERSION_GRCh37, VariantDetailsGRCh37SnvIndel, EntriesGRCh37SnvIndel),
            (GENOME_VERSION_GRCh38, VariantDetailsSnvIndel, EntriesSnvIndel),
        ]:
            version_obj = DataVersions.objects.filter(
                data_model_name=f"{genome_version}/ClingenAlleleRegistry"
            ).first()

            if not version_obj:
                max_key_id = entries_model.objects.aggregate(max_key=Max("key_id"))["max_key"] or 0
                version_obj = DataVersions(
                    data_model_name=f"{genome_version}/ClingenAlleleRegistry",
                    version=str(max_key_id),
                )
                version_obj.save()

            curr_key = int(version_obj.version)
            submitted = matched = 0
            logger.info(
                f'Attempting to register caids from key: {curr_key}'
            )
            while True:
                qs = join_series(
                    variant_details_model,
                    curr_key + 1,
                    curr_key + 1 + batch_size,
                )
                variants = list(qs)
                if not variants:
                    break

                try:
                    max_key, update_variants = register_caids(genome_version, variants)
                    variant_details_model.objects.using('clickhouse_write').bulk_update(update_variants, ["caid"])
                    submitted += len(variants)
                    matched += len(update_variants)
                    # Save current key on every iteration
                    curr_key = max_key
                    version_obj.version = curr_key
                    version_obj.save()
                except Exception as e:
                    logger.exception(
                        f"Failed in {genome_version}/ClingenAlleleRegistry curr_key: {curr_key}"
                    )
                    raise CommandError(
                        f"Failed in {genome_version}/ClingenAlleleRegistry curr_key: {curr_key}"
                    ) from e

            if submitted:
                slack_message = (
                    f"Matched ClinGen Allele IDs for {matched} of {submitted} recently loaded "
                    f"GRCh{genome_version} variants ({submitted - matched} unmatched)"
                )
                safe_post_to_slack(
                    SEQR_SLACK_DATA_ALERTS_NOTIFICATION_CHANNEL,
                    slack_message,
                )

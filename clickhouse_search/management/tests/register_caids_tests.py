import mock
import responses
from django.core.management import call_command
from django.core.management.base import CommandError
from django.test import TestCase
from settings import SEQR_SLACK_DATA_ALERTS_NOTIFICATION_CHANNEL


from clickhouse_search.management.commands.register_caids import ALLELE_REGISTRY_HEADERS
from clickhouse_search.models.search_models import (
    VariantDetailsSnvIndel,
)
from reference_data.models import DataVersions

def _registry_row(caid, start, ref, alt):
    return {
        '@id': f'http://reg.genome.network/allele/{caid}',
        'genomicAlleles': [{
            'chromosome': '1',
            'coordinates': [{
                'start': start, 'end': start + len(ref), 'referenceAllele': ref, 'allele': alt,
            }],
            'referenceGenome': 'GRCh38',
        }],
    }


MOCK_RESPONSE = [
    # The registry removed the VCF anchor and returned no gnomAD ID.
    _registry_row('CA997563845', 10146, 'CC', ''),
    _registry_row('CA997563840', 91511685, 'T', 'G'),
    {'errorType': 'InternalServerError'},
]


@mock.patch('clickhouse_search.management.commands.register_caids.logger')
@mock.patch("clickhouse_search.management.commands.register_caids.safe_post_to_slack")
class RegisterCaidsEmptyDatabaseTest(TestCase):
    databases = "__all__"
    fixtures = []

    @responses.activate
    def test_register_caids(self, mock_safe_post_to_slack, mock_logger):
        call_command("register_caids", batch_size=3)
        mock_logger.info.assert_called_with(
            'Attempting to register caids from key: 0'
        )
        mock_logger.warning.assert_not_called()
        dv_37 = DataVersions.objects.get(data_model_name='37/ClingenAlleleRegistry')
        self.assertEqual(dv_37.version, '0')
        dv_38 = DataVersions.objects.get(data_model_name='38/ClingenAlleleRegistry')
        self.assertEqual(dv_38.version, '0')


@mock.patch('clickhouse_search.management.commands.register_caids.logger')
@mock.patch("clickhouse_search.management.commands.register_caids.safe_post_to_slack")
class RegisterCaidsTest(TestCase):
    databases = "__all__"
    fixtures = ["variant_details_for_update"]

    @responses.activate
    def test_bad_responses(self, mock_safe_post_to_slack, mock_logger):
        responses.add(
            responses.PUT,
            "https://reg.genome.network/alleles",
            match=[
                responses.matchers.query_param_matcher({
                    "file": "vcf",
                    "fields": "none @id genomicAlleles externalRecords.gnomAD_4.id",
                }, strict_match=False),
            ],
            status=200,
            json={'errorType': 'InternalServerError'}
        )
        with self.assertRaisesMessage(CommandError, 'Failed in 38/ClingenAlleleRegistry curr_key: 3'):
            call_command("register_caids", batch_size=5)
        mock_safe_post_to_slack.assert_not_called()

        responses.add(
            responses.PUT,
            "https://reg.genome.network/alleles",
            match=[
                responses.matchers.query_param_matcher({
                    "file": "vcf",
                    "fields": "none @id genomicAlleles externalRecords.gnomAD_4.id",
                }, strict_match=False),
            ],
            status=400,
        )
        with self.assertRaisesMessage(CommandError, 'Failed in 38/ClingenAlleleRegistry curr_key: 3'):
            call_command("register_caids", batch_size=5)
        mock_safe_post_to_slack.assert_not_called()

        responses.reset()
        mock_safe_post_to_slack.reset_mock()
        mock_logger.reset_mock()

        responses.add(
            responses.PUT,
            "https://reg.genome.network/alleles",
            match=[
                responses.matchers.query_param_matcher({
                    "file": "vcf",
                    "fields": "none @id genomicAlleles externalRecords.gnomAD_4.id",
                }, strict_match=False),
            ],
            status=200,
            json={'non': 'list'}
        )
        with self.assertRaisesMessage(CommandError, 'Failed in 38/ClingenAlleleRegistry curr_key: 3'):
            call_command("register_caids", batch_size=5)
        mock_safe_post_to_slack.assert_not_called()
        mock_logger.exception.assert_called_with(
            'Failed in 38/ClingenAlleleRegistry curr_key: 3'
        )

    @responses.activate
    def test_failure(self, mock_safe_post_to_slack, mock_logger):
        responses.add(
            responses.PUT,
            "https://reg.genome.network/alleles",
            match=[
                responses.matchers.query_param_matcher({
                    "file": "vcf",
                    "fields": "none @id genomicAlleles externalRecords.gnomAD_4.id",
                }, strict_match=False),
            ],
            status=500,
        )
        with self.assertRaisesMessage(CommandError, 'Failed in 38/ClingenAlleleRegistry curr_key: 3'):
            call_command("register_caids", batch_size=5)
        mock_safe_post_to_slack.assert_not_called()
        mock_logger.exception.assert_called_with(
            'Failed in 38/ClingenAlleleRegistry curr_key: 3'
        )
        dv = DataVersions.objects.get(data_model_name='38/ClingenAlleleRegistry')
        self.assertEqual(dv.version, '3')

    @responses.activate
    def test_register_caids(self, mock_safe_post_to_slack, mock_logger):
        responses.add(
            responses.PUT,
            "https://reg.genome.network/alleles",
            match=[
                responses.matchers.query_param_matcher({
                    "file": "vcf",
                    "fields": "none @id genomicAlleles externalRecords.gnomAD_4.id",
                }, strict_match=False),
            ],
            status=200,
            json=MOCK_RESPONSE,
        )
        responses.add(
            responses.PUT, "https://reg.genome.network/alleles", status=200,
            json=[_registry_row('CA16716503', 10131, '', 'C'), {'errorType': 'InternalServerError'}],
        )
        call_command("register_caids", batch_size=3)
        self.assertEqual(len(responses.calls), 2)
        self.assertEqual(
            [call.request.body for call in responses.calls],
            [
                "\n".join(
                    [
                        *ALLELE_REGISTRY_HEADERS['38'],
                        '1\t91511686\t.\tT\tG\t.\t.\t.',
                        '1\t10146\t.\tACC\tA\t.\t.\t.',
                        '1\t94818\t.\tT\tC\t.\t.\t.',
                    ]
                ) + "\n",
                "\n".join(
                    [
                        *ALLELE_REGISTRY_HEADERS['38'],
                        '7\t143270172\t.\tA\tG\t.\t.\t.',
                        '7\t9310123\t.\tT\tC\t.\t.\t.',
                    ]
                ) + "\n",
            ],
        )
        mock_safe_post_to_slack.assert_has_calls([
            mock.call(SEQR_SLACK_DATA_ALERTS_NOTIFICATION_CHANNEL, "Matched ClinGen Allele IDs for 2 of 5 recently loaded GRCh38 variants (3 unmatched)"),
        ])
        dv_37 = DataVersions.objects.get(data_model_name='37/ClingenAlleleRegistry')
        self.assertEqual(dv_37.version, '11')
        dv_38 = DataVersions.objects.get(data_model_name='38/ClingenAlleleRegistry')
        self.assertEqual(dv_38.version, '10')
        mock_logger.info.assert_called_with("Matched CAIDs to 0 of 2 submitted variants")
        mock_logger.warning.assert_called_with("Registry errors: 1, unmatched variants: 2")
        self.assertListEqual(list(VariantDetailsSnvIndel.objects.order_by('key').values_list('variant_id', 'caid')), [
            ('1-10439-AC-A', 'CA16717152'),
            ('1-38724419-T-G', None),
            ('1-91502721-G-A', None),
            ('1-91511686-T-G', 'CA997563840'),
            ('1-10146-ACC-A', 'CA997563845'),
            ('1-94818-T-C', 'CA16717153'),
            ('7-143270172-A-G', None),
            ('7-9310123-T-C', None)
        ])

        # Ensure re-calling is a no-op
        responses.reset()
        mock_safe_post_to_slack.reset_mock()
        mock_logger.reset_mock()
        call_command("register_caids", batch_size=3)
        mock_logger.info.assert_called_with(
            'Attempting to register caids from key: 10',
        )
        mock_logger.warning.assert_not_called()
        mock_safe_post_to_slack.assert_not_called()
        self.assertEqual(len(responses.calls), 0)
        dv_37 = DataVersions.objects.get(data_model_name='37/ClingenAlleleRegistry')
        self.assertEqual(dv_37.version, '11')
        dv_38 = DataVersions.objects.get(data_model_name='38/ClingenAlleleRegistry')
        self.assertEqual(dv_38.version, '10')


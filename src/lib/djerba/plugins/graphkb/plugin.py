"""Djerba plugin for demonstration of pulling data from BCGSC's GraphKB using the pori_python API"""

import re
import logging
import pandas as pd
from djerba.plugins.base import plugin_base
import djerba.core.constants as core_constants

from graphkb import GraphKBConnection
from graphkb.match import match_positional_variant
from graphkb.util import FeatureNotFoundError
from graphkb.constants import BASE_RETURN_PROPERTIES, GENERIC_RETURN_PROPERTIES
from graphkb.util import convert_to_rid_list
from graphkb.util import convert_aa_3to1

# To parse the VCF
from pysam import VariantFile

class main(plugin_base):
        PRIORITY = 200
        PLUGIN_VERSION = '0.0.1a'

        # Return properties should be customized to the users needs
        return_props = (
                       BASE_RETURN_PROPERTIES
                       + ['sourceId', 'source.name', 'source.displayName']
                       + [f'conditions.{p}' for p in GENERIC_RETURN_PROPERTIES]
                       + [f'subject.{p}' for p in GENERIC_RETURN_PROPERTIES]
                       + [f'evidence.{p}' for p in GENERIC_RETURN_PROPERTIES]
                       + [f'relevance.{p}' for p in GENERIC_RETURN_PROPERTIES]
                       + [f'evidenceLevel.{p}' for p in GENERIC_RETURN_PROPERTIES]
                      )

	# For more meaningful annotation from GraphKB assign a preferred transcript to report relative to, for each gene
        canonical_transcripts = []

        # Names for the parameters in a case's config.ini section [graphkb]
        GRAPHKB_VCF_INPUTFILE = 'input_snpeff_vcf'
        GRAPHKB_CANONICAL_TRANSCRIPT_INPUTFILE = 'canonical_transcripts_tsv'
        GRAPHKB_URL_ATTR = 'graphkb_url'
        GRAPHKB_USER_ATTR = 'graphkb_user'
        GRAPHKB_PASSWD_ATTR = 'graphkb_passwd'
        # Describe the data results table columns generated in extract() below
        GRAPHKB_OUTPUT_COLUMNS = ['Variant Name', 'Variant Matches', 'Statement', 'Relevance', 'Subject', 'Source', 'Evidence']

        # __init__ is inherited from the parent class

        # Helper method to parse snpEff output into the desired fields.
        def parse_eff(eff):
                match = re.match(r'^[^(]+\((.+)\)$', eff)
                if match:
                        [impact, functional_class, codon_change, aa_change, _, gene_name, transcript_biotype, gene_coding, transcript_id, _, genotype_allele ] = match.group(1).split('|')[:11]

                        changes = aa_change.split('/')
                        protein_changes = [p for p in changes if p.startswith('p.')]
                        cds_changes = [p for p in changes if p.startswith('c.')]

                        return [
                              impact, 
                              gene_name,
                              transcript_biotype,
                              gene_coding, 
                              transcript_id, 
                              protein_changes[0] if protein_changes else None, 
                              cds_changes[0] if cds_changes else None,
                              genotype_allele
                            ]
                raise NotImplementedError('cannot parse snpEff string. Does not match the expected pattern')

        def pick_effect(self, record):
                non_canonical = []

                for eff in record.info['EFF']:
                        [impact, gene_name, transcript_biotype, gene_coding, transcript_id, protein_change, cds_change, alt_allele] = main.parse_eff(eff)

                        # Prefer reporting a canonical annotation if available.
                        if transcript_id in self.canonical_transcripts:
                                return [impact, gene_name, transcript_biotype, gene_coding, transcript_id, protein_change, cds_change, alt_allele]
                        non_canonical.append([impact, gene_name, transcript_biotype, gene_coding, transcript_id, protein_change, cds_change, alt_allele])

                return non_canonical[0]

        def configure(self, config):
                config = self.apply_defaults(config)
                return config

        def extract(self, config):
                wrapper = self.get_config_wrapper(config)
                attributes = wrapper.get_my_attributes()
                self.check_attributes_known(attributes)

                canonical_df = pd.read_csv(wrapper.get_my_string(self.GRAPHKB_CANONICAL_TRANSCRIPT_INPUTFILE), sep='\t')
                canonical_df['unversioned'] = canonical_df['Transcript stable ID version'].str.split('.').str[0]
                canonical_transcripts = set(canonical_df['Transcript stable ID version'].unique().tolist() + canonical_df['unversioned'].unique().tolist())

                # Connect to the specified GraphKB instance
                GKB_API_URL = wrapper.get_my_string(self.GRAPHKB_URL_ATTR)
                GKB_USER = wrapper.get_my_string(self.GRAPHKB_USER_ATTR)
                GKB_PASSWORD = wrapper.get_my_string(self.GRAPHKB_PASSWD_ATTR)
                self.logger.info(f"Connecting to GraphKB API at {GKB_API_URL} with credentials {GKB_USER}/{GKB_PASSWORD}")
                graphkb_conn = GraphKBConnection(GKB_API_URL, use_global_cache=False)
                graphkb_conn.login(GKB_USER, GKB_PASSWORD, True) # True = use BCGSC demo login

                # Load the case's variants from the VCF file provided in config.ini
                fh = VariantFile(wrapper.get_my_string(self.GRAPHKB_VCF_INPUTFILE))

                # Create the list of protein coding variants to annotate using the info at the GraphKB endpoint.
                variants = []

                for record in fh.fetch():
                        [impact, gene_name, transcript_biotype, gene_coding, transcript_id, protein_change, cds_change, alt_allele] = self.pick_effect(record)
 
                        if protein_change:
                                protein_change = convert_aa_3to1(protein_change)

                        variants.append({
                                          'gene': gene_name,
                                          'transcript': transcript_id,
                                          'chromosome': record.chrom,
                                          'startPosition': record.pos,
                                          'endPosition': record.pos + record.rlen,
                                          'proteinChange': protein_change or cds_change,  # if no protein change use cds here instead
                                          'refSeq': record.ref,
                                          'altSeq': alt_allele,
                                          'hgvsProtein': f'{gene_name}:{protein_change}' if protein_change else '',
                                          'hgvsCds': f'{transcript_id}:{cds_change}' if cds_change else ''
                                        })

                graphkb_results = []
                for variant in variants:
                        if not variant['hgvsProtein']:
                                continue
                        variant_name = variant['gene'] + ':' + variant['proteinChange']
                        try:
                                variant_matches = match_positional_variant(graphkb_conn, variant_name)
                                if variant_matches:
                                        statements = graphkb_conn.query(
                                        {
                                           'target': 'Statement',
                                           'filters': {'conditions': convert_to_rid_list(variant_matches), 'operator': 'CONTAINSANY'},
                                           'returnProperties': self.return_props,
                                        })

                                        # For each statement in GraphKB for this variant, make an evidence table line.
                                        for statement in statements:
                                                graphkb_results.append("<td>"+"</td><td>".join([
                                                        variant_name, 
                                                str(len(variant_matches)), 
                                                ';'.join([c['displayName'] for c in statement['conditions'] if c['@class'].endswith('Variant')]),
                                                  statement['relevance']['displayName'],
                                                  statement['subject']['displayName'],
                                                  statement['source']['displayName'] if statement['source'] else '',
                                                  ';'.join([c['displayName'] for c in statement['evidence']])]
                                                )+"</td>")
                        except FeatureNotFoundError:
                                pass # if the gene isn't in the db, there will not be annotations
                        except Exception as err:
                                print(variant_name, err)
        
                data = {
                        'plugin_name': 'GraphKB plugin',
                        'version': self.PLUGIN_VERSION,
                        'priorities': wrapper.get_my_priorities(),
                        'attributes': attributes,
			'merge_inputs': {},
                        'results': {
                                'table': graphkb_results
                        }
                }
                return data

        def render(self, data):
                output = [
#                        "<br/><br/><br/><br/><br/><h1>GraphKB variant results, using GraphKB instance at {0}</h1><table><tr>".format(data['attributes'][self.GRAPHKB_URL_ATTR]),
                        "<br/><hr/><div><h2>GraphKB variant results</h2>",
                        "<table><th><td>"+"</td><td>".join(self.GRAPHKB_OUTPUT_COLUMNS)+"</td></th><tr>",
                        "</tr><tr>".join(data['results']['table']),
                        "</tr></table></div>"
                        ]
                return "".join(output)

        def specify_params(self):
                self.logger.debug("Specifying params for plugin GraphKB")
                self.add_ini_required(self.GRAPHKB_VCF_INPUTFILE)
                self.add_ini_required(self.GRAPHKB_CANONICAL_TRANSCRIPT_INPUTFILE)
                self.set_ini_default(core_constants.ATTRIBUTES, 'research')
                self.set_ini_default(self.GRAPHKB_URL_ATTR, 'https://pori-demo.bcgsc.ca/graphkb-api/api')
                self.set_ini_default(self.GRAPHKB_USER_ATTR, 'colab_demo')
                self.set_ini_default(self.GRAPHKB_PASSWD_ATTR, 'colab_demo')
                self.set_priority_defaults(self.PRIORITY)



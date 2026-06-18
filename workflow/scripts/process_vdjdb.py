#!/usr/bin/env python
"""Create paired TCR sequences from the VDJdb."""

import logging
import re
from typing import TYPE_CHECKING

import pandas as pd
import tidytcells

from tcr_pmhc_structure_review.apps._log import setup_logger
from tcr_pmhc_structure_review.utils import get_cdr_sequences, stitch_sequence

if TYPE_CHECKING:
    from snakemake.iocontainers import snakemake  # noqa: TC004

logger = logging.getLogger()
setup_logger(logger, level=snakemake.config['log_level'])

REFERENCE_10X = (
    'https://www.10xgenomics.com/resources/application-notes/a-new-way-of-exploring-immunity-linking-'
    'highly-multiplexed-antigen-recognition-to-immune-repertoire-and-phenotype/#'
)

logger.info('Loading VDJdb from %s', snakemake.input[0])
vdjdb = pd.read_csv(
    snakemake.input[0],
    delimiter='\t',
    dtype={'Structure model with contacts': str, 'Structure good quality model': str},
)

logger.info('Removing non-human or mouse sequences')
vdjdb['species_simple'] = vdjdb['Species'].map(
    {'HomoSapiens': 'human', 'MusMusculus': 'mouse', 'MacacaMulatta': 'monkey'}
)
vdjdb = vdjdb[vdjdb['species_simple'].isin(('human', 'mouse'))]

logger.info('Removing 10x data')
vdjdb = vdjdb[(pd.col('Reference') != REFERENCE_10X)]

logger.info('Standardising TCR information with tidytcells')
vdjdb['CDR3'] = vdjdb['CDR3'].map(tidytcells.junction.standardise)

vdjdb.loc[pd.col('species_simple') == 'human', ['V', 'J']] = vdjdb.loc[
    pd.col('species_simple') == 'human', ['V', 'J']
].map(
    tidytcells.tr.standardise,
    species='homosapiens',
    precision='allele',
    log_failures=False,
)

vdjdb.loc[pd.col('species_simple') == 'mouse', ['V', 'J']] = vdjdb.loc[
    pd.col('species_simple') == 'mouse', ['V', 'J']
].map(
    tidytcells.tr.standardise,
    species='musmusculus',
    precision='allele',
    log_failures=False,
)

vdjdb = vdjdb[~vdjdb['V'].isna() & ~vdjdb['CDR3'].isna() & ~vdjdb['J'].isna() & ~vdjdb['species_simple'].isna()]
vdjdb = vdjdb[vdjdb['V'].map(lambda gene: '*' in gene) & vdjdb['J'].map(lambda gene: '*' in gene)]

logger.info('Pairing sequences')
paired_vdjdb = (
    vdjdb[(pd.col('complex.id') != 0) & (pd.col('Gene') == 'TRA')]
    .set_index('complex.id')
    .join(
        vdjdb[(pd.col('complex.id') != 0) & (pd.col('Gene') == 'TRB')].set_index('complex.id'),
        lsuffix='_alpha',
        rsuffix='_beta',
    )
)

column_names = {
    re.sub('_alpha$', '', column_name) for column_name in paired_vdjdb.columns if column_name.endswith('_alpha')
} & {re.sub('_beta$', '', column_name) for column_name in paired_vdjdb.columns if column_name.endswith('_beta')}

for column_name in column_names:
    if (paired_vdjdb[column_name + '_alpha'] == paired_vdjdb[column_name + '_beta']).all():
        paired_vdjdb[column_name] = paired_vdjdb[column_name + '_alpha']
        paired_vdjdb = paired_vdjdb.drop([column_name + '_alpha', column_name + '_beta'], axis='columns')

logger.info('Creating full sequences')


def _stitch_sequence(v_gene: str, j_gene: str, cdr3: str, species: str) -> str | None:
    try:
        return stitch_sequence(v_gene, j_gene, cdr3, species)

    except Exception:  # noqa: BLE001 Stitchr throws base exceptions sometimes
        return None


paired_vdjdb['full_sequence_alpha'] = paired_vdjdb.apply(
    lambda row: _stitch_sequence(row['V_alpha'], row['J_alpha'], row['CDR3_alpha'], row['species_simple_alpha']), axis=1
)
paired_vdjdb['full_sequence_beta'] = paired_vdjdb.apply(
    lambda row: _stitch_sequence(row['V_beta'], row['J_beta'], row['CDR3_beta'], row['species_simple_beta']), axis=1
)
paired_vdjdb = paired_vdjdb[~paired_vdjdb['full_sequence_alpha'].isna() & ~paired_vdjdb['full_sequence_beta'].isna()]
paired_vdjdb = paired_vdjdb[
    ~paired_vdjdb['full_sequence_alpha'].map(lambda sequence: '*' in sequence)
    & ~paired_vdjdb['full_sequence_beta'].map(lambda sequence: '*' in sequence)
]

logger.info('Extracting CDR sequences')
paired_vdjdb[['cdr1_alpha', 'cdr2_alpha', 'cdr3_alpha']] = (
    paired_vdjdb['full_sequence_alpha'].map(get_cdr_sequences).apply(pd.Series)
)
paired_vdjdb[['cdr1_beta', 'cdr2_beta', 'cdr3_beta']] = (
    paired_vdjdb['full_sequence_beta'].map(get_cdr_sequences).apply(pd.Series)
)

logger.info('Outputting VDJdb to %s', snakemake.output[0])
paired_vdjdb.to_csv(snakemake.output[0], index=False)

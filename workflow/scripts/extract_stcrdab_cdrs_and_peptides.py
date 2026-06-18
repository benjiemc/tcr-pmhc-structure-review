#!/usr/bin/env python
"""Extract CDR sequences for all STCRDab structures."""

import logging
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.Structure import Structure
from Bio.SeqUtils import IUPACData

from tcr_pmhc_structure_review.apps._log import setup_logger
from tcr_pmhc_structure_review.imgt_numbering import IMGT_CDR1, IMGT_CDR2, IMGT_CDR3

if TYPE_CHECKING:
    from snakemake.iocontainers import snakemake  # noqa: TC004

logger = logging.getLogger()
setup_logger(logger, level=snakemake.config['log_level'])


def get_cdrs(row: pd.Series, structure: Structure) -> pd.Series:
    """Get CDR sequences from summary line."""
    cdrs = {}
    for chain_type in 'Achain', 'Bchain', 'Gchain', 'Dchain':
        chain_type_format = {'Achain': 'alpha', 'Bchain': 'beta', 'Gchain': 'gamma', 'Dchain': 'delta'}[chain_type]
        logger.debug('Getting CDRs for %s chain: %s', chain_type_format, row[chain_type])

        cdrs[f'cdr1_{chain_type_format}'] = []
        cdrs[f'cdr2_{chain_type_format}'] = []
        cdrs[f'cdr3_{chain_type_format}'] = []

        if not pd.isna(row[chain_type]):
            for residue in structure[0][row[chain_type]]:
                if residue.id[1] in IMGT_CDR1:
                    cdrs[f'cdr1_{chain_type_format}'].append(
                        IUPACData.protein_letters_3to1[residue.get_resname().title()]
                    )

                elif residue.id[1] in IMGT_CDR2:
                    cdrs[f'cdr2_{chain_type_format}'].append(
                        IUPACData.protein_letters_3to1[residue.get_resname().title()]
                    )

                elif residue.id[1] in IMGT_CDR3:
                    cdrs[f'cdr3_{chain_type_format}'].append(
                        IUPACData.protein_letters_3to1[residue.get_resname().title()]
                    )

    cdrs = {number: ''.join(amino_acids) for number, amino_acids in cdrs.items()}
    cdrs = pd.Series(cdrs)

    return cdrs


def get_cdrs_and_peptide(row: pd.Series, stcrdab_path: Path) -> pd.Series:
    """Get CDRs and peptide from STCRDab line."""
    logger.debug('Loading %s', row['pdb'])

    pdb_parser = PDBParser(QUIET=True)
    structure = pdb_parser.get_structure(row['pdb'], str(stcrdab_path / f"imgt/{row['pdb']}.pdb"))

    cdrs = get_cdrs(row, structure)

    if row['antigen_type'] == 'peptide':
        logger.debug('Getting peptide from %s chain', row['antigen_chain'])
        peptide = ''.join(
            [
                IUPACData.protein_letters_3to1.get(residue.get_resname().title(), '*')
                for residue in structure[0][row['antigen_chain']]
            ]
        )

    else:
        peptide = None

    return pd.concat([cdrs, pd.Series({'peptide': peptide})])


stcdab_path = Path(snakemake.input[0])
stcrdab_summary_path = str(stcdab_path / 'db_summary.dat')

logger.info('Loading STCRDab summary from %s', stcrdab_summary_path)

stcrdab_summary = pd.read_csv(stcrdab_summary_path, delimiter='\t')

logger.info('Collecting CDR sequences')
cdrs_and_peptides = stcrdab_summary.apply(get_cdrs_and_peptide, stcrdab_path=stcdab_path, axis=1)

logger.info('Outputting to %s', snakemake.output[0])
output = pd.concat([stcrdab_summary, cdrs_and_peptides], axis=1)
output.to_csv(snakemake.output[0], index=False)

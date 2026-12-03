import unittest

import pypgx
from pypgx import sdk
import pandas as pd
import numpy as np
from fuc import pyvcf, common

class TestPypgx(unittest.TestCase):

    def test_allele_table(self):
        df = pypgx.load_allele_table()

        for assembly in ['GRCh37', 'GRCh38']:
            # Find duplicate alleles with the same definition.
            # The same definition may apply to multiple genes (e.g., rs12979860 for IFNL3 and IFNL4).
            i = df[['Gene', f'{assembly}Core', 'SV']].dropna().duplicated(keep=False)
            l = sorted(df[['Gene', f'{assembly}Core', 'SV']].dropna()[i][f'{assembly}Core'].to_list())
            if l:
                raise ValueError(f'Found duplicate alleles in {assembly}: {l}')

            def one_row(r):
                if pd.isna(r[f'{assembly}Core']):
                    pass
                else:
                    ordered = ','.join(sorted(r[f'{assembly}Core'].split(','), key=lambda x: common.parse_variant(x)[1]))
                    if r[f'{assembly}Core'] != ordered:
                        raise ValueError(f"Variant are not sorted: '{r[f'{assembly}Core']}' should be changed to '{ordered}'")

            df.apply(one_row, axis=1)

        self.assertEqual(pypgx.list_genes(), list(df.Gene.unique()))

        # Every function must be sortable by the sort_alleles method.
        missing = set(df.Function) - set(pypgx.api.core.FUNCTION_ORDER)
        if missing:
            raise ValueError(f'Functions missing from FUNCTION_ORDER: {sorted(missing)}')

    def test_diplotype_table(self):
        df1 = pypgx.load_diplotype_table()
        df2 = pypgx.load_gene_table()
        self.assertEqual(len(df1.Gene.unique()), df2.PhenotypeMethod.value_counts()['Diplotype'])

    def test_equation_table(self):
        df1 = pypgx.load_equation_table()
        df2 = pypgx.load_gene_table()
        self.assertEqual(len(df1.Gene.unique()), df2.PhenotypeMethod.value_counts()['Score'])

    def test_priority_table(self):
        df = pypgx.load_phenotype_table()
        a = [x for x in pypgx.list_genes() if pypgx.has_phenotype(x)]
        b = list(df.Gene.unique())
        self.assertEqual(a, b)

    def test_definition_table(self):
        df1 = pypgx.load_allele_table()
        df2 = pypgx.load_variant_table()
        def one_row(r):
            for assembly in ['GRCh37', 'GRCh38']:
                other = 'GRCh38' if assembly == 'GRCh37' else 'GRCh37'
                variant = r[f'{assembly}Name']
                if pd.isna(variant):
                    return
                chrom, pos, ref, alt = common.parse_variant(variant)
                if not (chrom == r.Chromosome and
                        pos == r[f'{assembly}Position'] and
                        ref == r[f'{assembly}Allele'] and
                        (alt == r.Variant or alt == r[f'{other}Allele'])):
                        raise ValueError(f'Incorrect variant data: {variant}')
        df2.apply(one_row, axis=1)
        for gene in pypgx.list_genes():
            temp1 = df1[df1.Gene == gene]
            temp2 = df2[df2.Gene == gene]
            for assembly in ['GRCh37', 'GRCh38']:
                variants = []
                for i, r in temp1.iterrows():
                    if not pd.isna(r[f'{assembly}Core']):
                        for variant in r[f'{assembly}Core'].split(','):
                            if variant not in variants:
                                variants.append(variant)
                    if not pd.isna(r[f'{assembly}Tag']):
                        for variant in r[f'{assembly}Tag'].split(','):
                            if variant not in variants:
                                variants.append(variant)
                s = temp2[f'{assembly}Name'].unique()
                diff = set(variants) ^ set(s[~pd.isna(s)])
                if diff:
                    raise ValueError(gene, assembly, diff)

    def test_target_gene_validation(self):
        # Methods that take a target gene must reject a non-target gene no
        # matter what else they are given. In particular the check must not
        # depend on the number of alleles passed in, since those methods used
        # to validate the gene only as a side effect of comparing alleles.
        methods = {
            'collapse_alleles (empty)': lambda g: pypgx.collapse_alleles(g, []),
            'collapse_alleles (single)': lambda g: pypgx.collapse_alleles(g, ['*1']),
            'collapse_alleles (duplicate)': lambda g: pypgx.collapse_alleles(g, ['*1', '*1']),
            'collapse_alleles (pair)': lambda g: pypgx.collapse_alleles(g, ['*1', '*2']),
            'get_default_allele': lambda g: pypgx.get_default_allele(g),
            'get_ref_allele': lambda g: pypgx.get_ref_allele(g),
            'get_variant_synonyms': lambda g: pypgx.get_variant_synonyms(g),
            'is_legit_allele': lambda g: pypgx.is_legit_allele(g, '*1'),
            'list_alleles': lambda g: pypgx.list_alleles(g),
            'list_functions': lambda g: pypgx.list_functions(g),
            'list_phenotypes': lambda g: pypgx.list_phenotypes(g),
            'list_variants': lambda g: pypgx.list_variants(g),
            'get_function': lambda g: pypgx.get_function(g, '*1'),
            'sort_alleles (empty)': lambda g: pypgx.sort_alleles([], by='priority', gene=g),
            'sort_alleles (single)': lambda g: pypgx.sort_alleles(['*1'], by='priority', gene=g),
        }

        # A gene that is absent from the gene table, a control gene, and a
        # pseudogene. None of them is a target gene.
        for gene in ['NOTAGENE', 'EGFR', 'CYP2D7']:
            for name, method in methods.items():
                with self.assertRaises(sdk.utils.NotTargetGeneError,
                                       msg=f'{name} did not reject {gene}'):
                    method(gene)

        # Sorting by name does not need a gene, and most of the pipeline calls
        # it that way, so it must keep working without one.
        self.assertEqual(pypgx.sort_alleles(['*10', '*4'], by='name'), ['*4', '*10'])
        self.assertEqual(pypgx.sort_alleles([], by='name'), [])
        with self.assertRaises(ValueError):
            pypgx.sort_alleles([], by='priority')

        # Methods that legitimately accept a non-target gene must not start
        # rejecting one. The exon methods are called with a paralog, which is
        # a pseudogene, when plotting a gene model.
        self.assertEqual(pypgx.get_paralog('CYP2D6'), 'CYP2D7')
        self.assertTrue(pypgx.get_exon_starts('CYP2D7'))
        self.assertTrue(pypgx.get_exon_ends('CYP2D7'))
        self.assertTrue(pypgx.get_region('EGFR'))

    def test_predict_alleles(self):
        a = pypgx.predict_alleles('test-data/CYP4F2-GRCh37.zip')
        b = pypgx.predict_alleles('test-data/CYP4F2-GRCh38.zip')
        self.assertEqual(['*1;', '*2;', ';', '*2:19-16008388-A-C:0.5;*1:default;'], a.data.loc['A'].to_list(), b.data.loc['A'].to_list())

if __name__ == '__main__':
    unittest.main()

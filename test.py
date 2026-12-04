"""
Test suite for PyPGx.

Run the whole suite with::

    $ python -m unittest test -v

or a single class/method with, for example::

    $ python -m unittest test.TestGenotype -v
    $ python -m unittest test.TestGenotype.test_cyp2d6_tandems -v

The suite is written against the packaged data tables and synthetic inputs
only, so it needs neither the ``pypgx-bundle`` directory nor any external
program (bcftools, samtools, Beagle). Tests that would need those are
deliberately absent; everything else is covered here.
"""

# Matplotlib must be put in a headless backend before pypgx is imported,
# because importing pypgx imports pypgx.api.plot, which imports pyplot.
import matplotlib
matplotlib.use('Agg')

import contextlib
import io
import os
import tempfile
import unittest
import warnings
import zipfile

import pypgx
from pypgx import sdk
from pypgx.api import core, genotype, plot, utils
import pandas as pd
import numpy as np
import pysam
from fuc import pyvcf, pycov, common

###########
# Helpers #
###########

VCF_META = ['##fileformat=VCFv4.2']


@contextlib.contextmanager
def quiet():
    """Swallow stdout. Archive.to_file and the CNV callers print banners."""
    buffer = io.StringIO()
    with contextlib.redirect_stdout(buffer):
        yield buffer


@contextlib.contextmanager
def in_temp_dir():
    """Run inside a throwaway working directory."""
    original = os.getcwd()
    with tempfile.TemporaryDirectory() as t:
        os.chdir(t)
        try:
            yield t
        finally:
            os.chdir(original)


@contextlib.contextmanager
def temporary_bundle():
    """
    Point ``PYPGX_BUNDLE`` at an empty directory.

    predict_cnv builds the path to the packaged CNV caller before it checks
    whether a caller was supplied, so it needs the pypgx-bundle directory to
    exist even when it is handed its own model. Tests that would otherwise
    depend on the developer having downloaded the bundle use this; see
    TestCopyNumber.test_predict_cnv_should_not_need_the_bundle.
    """
    original = os.environ.get('PYPGX_BUNDLE')
    with tempfile.TemporaryDirectory() as t:
        os.environ['PYPGX_BUNDLE'] = t
        try:
            yield t
        finally:
            if original is None:
                os.environ.pop('PYPGX_BUNDLE', None)
            else:
                os.environ['PYPGX_BUNDLE'] = original


@contextlib.contextmanager
def no_warnings():
    """Silence warnings that a test deliberately triggers but does not check."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        yield


def vcf_frame(rows, samples=('A',), fmt='GT:AD:DP', chrom='19'):
    """
    Build a VcfFrame from compact tuples.

    Each row is ``(pos, ref, alt, value_for_sample_1, ...)``.
    """
    data = {x: [] for x in pyvcf.HEADERS}
    for sample in samples:
        data[sample] = []
    for row in rows:
        pos, ref, alt = row[0], row[1], row[2]
        data['CHROM'].append(chrom)
        data['POS'].append(pos)
        data['ID'].append('.')
        data['REF'].append(ref)
        data['ALT'].append(alt)
        data['QUAL'].append('.')
        data['FILTER'].append('.')
        data['INFO'].append('.')
        data['FORMAT'].append(fmt)
        for i, sample in enumerate(samples):
            data[sample].append(row[3 + i])
    return pyvcf.VcfFrame.from_dict(VCF_META, data)


def bgzipped_vcf(vf, directory, name='input.vcf'):
    """Write a VcfFrame as a BGZF compressed and indexed VCF; return its path."""
    path = f'{directory}/{name}'
    vf.to_file(path)
    pysam.tabix_index(path, preset='vcf', force=True)
    return f'{path}.gz'


def alleles_archive(gene, rows, assembly='GRCh37', platform='WGS'):
    """
    Build a SampleTable[Alleles] archive.

    ``rows`` maps sample name to
    ``[Haplotype1, Haplotype2, AlternativePhase, VariantData]``.
    """
    data = pd.DataFrame(rows).T
    data.columns = ['Haplotype1', 'Haplotype2', 'AlternativePhase',
                    'VariantData']
    metadata = {
        'Gene': gene,
        'Assembly': assembly,
        'Platform': platform,
        'SemanticType': 'SampleTable[Alleles]',
    }
    return sdk.Archive(metadata, data)


def cnv_archive(gene, calls, assembly='GRCh37'):
    """Build a SampleTable[CNVCalls] archive from a {sample: CNV} mapping."""
    data = pd.DataFrame({'CNV': list(calls.values())}, index=list(calls))
    metadata = {
        'Gene': gene,
        'Assembly': assembly,
        'SemanticType': 'SampleTable[CNVCalls]',
    }
    return sdk.Archive(metadata, data)


def genotypes_archive(gene, calls, assembly='GRCh37'):
    """Build a SampleTable[Genotypes] archive from a {sample: genotype} map."""
    data = pd.DataFrame({'Genotype': list(calls.values())}, index=list(calls))
    metadata = {
        'Gene': gene,
        'Assembly': assembly,
        'SemanticType': 'SampleTable[Genotypes]',
    }
    return sdk.Archive(metadata, data)


def results_archive(gene, data, assembly='GRCh37'):
    """Build a SampleTable[Results] archive from a dict of columns."""
    metadata = {
        'Gene': gene,
        'Assembly': assembly,
        'SemanticType': 'SampleTable[Results]',
    }
    return sdk.Archive(metadata, pd.DataFrame(data))


def call_one(gene, haplotype1, haplotype2, variant_data, cnv=None,
             assembly='GRCh37'):
    """Run call_genotypes for a single sample and return its genotype."""
    alleles = alleles_archive(
        gene, {'S': [haplotype1, haplotype2, ';', variant_data]},
        assembly=assembly)
    calls = None if cnv is None else cnv_archive(gene, {'S': cnv},
                                                 assembly=assembly)
    with no_warnings():
        archive = pypgx.call_genotypes(alleles=alleles, cnv_calls=calls)
    return archive.data.Genotype['S']


# A representative heterozygous haplotype pair per gene with SV, used to drive
# every genotyper. The second allele always carries a real core variant so the
# allele fraction branches of _call_duplication are exercised.
SV_GENE_SAMPLES = {
    'CYP2A6': ('*1;', '*2;', '*2:19-41356379-T-A:0.9;*1:default;'),
    'CYP2B6': ('*1;', '*6;', '*6:19-41512841-G-T:0.9;*1:default;'),
    'CYP2D6': ('*1;', '*4;', '*4:22-42524947-C-T:0.9;*1:default;'),
    'CYP2E1': ('*1;', '*7;', '*7:10-135340308-C-T:0.9;*1:default;'),
    'CYP4F2': ('*1;', '*3;', '*3:19-15990431-C-T:0.9;*1:default;'),
    'G6PD': ('B (reference);', 'A;',
             'A:X-153762634-C-T:0.9;B (reference):default;'),
    'GSTM1': ('*A;', '*B;', '*B:1-110233138-G-C:0.9;*A:default;'),
    'GSTT1': ('*A;', '*A;', '*A:default;'),
    'SLC22A2': ('*K432Q;', '*3;', '*K432Q:6-160670285-G-C:0.9;*3:default;'),
    'SULT1A1': ('*1;', '*2;', '*2:16-28617485-G-A:0.9;*1:default;'),
    'UGT1A4': ('*1;', '*2;', '*2:2-234627536-T-G:0.9;*1:default;'),
    'UGT2B15': ('*1;', '*2;', '*2:4-69536132-A-C:0.9;*1:default;'),
    'UGT2B17': ('*1;', '*1;', '*1:default;'),
}

# GSTM1 has the smallest region of any gene with SV (about 12 kb), which keeps
# the copy number fixtures below cheap to build and process.
CN_GENE = 'GSTM1'
CN_VARIANT = (110233138, 'G', 'C')


def copy_number_fixture(gene=CN_GENE, step=50, normal=6, deleted=6, seed=1):
    """
    Build a synthetic read depth fixture for a gene with SV.

    Returns ``(depth_of_coverage, control_statistics, labels)`` where the
    samples named ``N*`` have flat depth and the samples named ``D*`` have a
    half-depth block in the middle, i.e. a whole gene deletion.
    """
    chrom, start, end = common.parse_region(
        pypgx.get_region(gene, assembly='GRCh37'))
    positions = list(range(start, end + 1, step))
    rng = np.random.default_rng(seed)
    columns = {}
    labels = {}

    for i in range(normal):
        name = f'N{i}'
        columns[name] = 60.0 + rng.normal(0, 1, len(positions))
        labels[name] = 'Normal'

    for i in range(deleted):
        name = f'D{i}'
        values = 60.0 + rng.normal(0, 1, len(positions))
        values[int(len(positions) * 0.3):int(len(positions) * 0.7)] = 30.0
        columns[name] = values
        labels[name] = 'WholeDel1'

    frame = pd.DataFrame(
        {'Chromosome': chrom, 'Position': positions, **columns})
    depth_of_coverage = sdk.Archive(
        {
            'Assembly': 'GRCh37',
            'Platform': 'WGS',
            'SemanticType': 'CovFrame[DepthOfCoverage]',
        },
        pycov.CovFrame(frame),
    )

    n = len(columns)
    statistics = pd.DataFrame(
        {
            'count': [len(positions)] * n,
            'mean': [60.0] * n,
            'std': [1.0] * n,
            'min': [55.0] * n,
            '25%': [59.0] * n,
            '50%': [60.0] * n,
            '75%': [61.0] * n,
            'max': [65.0] * n,
        },
        index=list(columns),
    )
    control_statistics = sdk.Archive(
        {
            'Control': 'VDR',
            'Assembly': 'GRCh37',
            'Platform': 'WGS',
            'SemanticType': 'SampleTable[Statistics]',
        },
        statistics,
    )

    return depth_of_coverage, control_statistics, labels


###############
# Data tables #
###############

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


class TestTables(unittest.TestCase):
    """Invariants that every packaged data table must satisfy."""

    def test_loaders_return_independent_copies(self):
        # The loaders hand out copies of one cached frame. A caller that
        # modifies what it got back must not corrupt the cache for everyone
        # else, which is what makes the lru_cache in _read_table safe.
        loaders = [
            pypgx.load_allele_table,
            pypgx.load_cnv_table,
            pypgx.load_cpic_table,
            pypgx.load_diplotype_table,
            pypgx.load_equation_table,
            pypgx.load_gene_table,
            pypgx.load_phenotype_table,
            pypgx.load_recommendation_table,
            pypgx.load_variant_table,
        ]
        for loader in loaders:
            with self.subTest(loader=loader.__name__):
                first = loader()
                second = loader()
                self.assertIsNot(first, second)
                self.assertTrue(first.equals(second))
                self.assertFalse(first.empty)
                original = first.iloc[0, 0]
                first.iloc[0, 0] = 'MUTATED BY TEST'
                self.assertEqual(loader().iloc[0, 0], original)

    def test_read_table_is_cached(self):
        self.assertIs(core._read_table('gene-table'),
                      core._read_table('gene-table'))

    def test_recommendation_table_keeps_literal_none(self):
        # pandas 2.0+ reads the string 'None' as a missing value. The
        # recommendation table stores it literally, so na_filter must stay off
        # for that table and only for that table (issue #114).
        df = pypgx.load_recommendation_table()
        self.assertTrue((df.Gene2 == 'None').any())
        self.assertFalse(df.isna().values.any())
        self.assertIn('recommendation-table', core.NA_FILTER_OFF)
        self.assertTrue(pypgx.load_variant_table().Impact.isna().any())

    def test_variant_table_chromosome_is_string(self):
        # The X chromosome and the 'chr'-less autosomes must compare equal to
        # the strings parsed out of variant names.
        df = pypgx.load_variant_table()
        self.assertTrue(all(isinstance(x, str) for x in df.Chromosome))
        self.assertIn('X', set(df.Chromosome))

    def test_gene_table_regions_and_exons(self):
        df = pypgx.load_gene_table()
        for _, r in df.iterrows():
            for assembly in ['GRCh37', 'GRCh38']:
                with self.subTest(gene=r.Gene, assembly=assembly):
                    _, start, end = common.parse_region(r[f'{assembly}Region'])
                    self.assertLess(start, end)
                    starts = pypgx.get_exon_starts(r.Gene, assembly=assembly)
                    ends = pypgx.get_exon_ends(r.Gene, assembly=assembly)
                    self.assertEqual(len(starts), len(ends))
                    self.assertEqual(starts, sorted(starts))
                    self.assertTrue(all(a < b for a, b in zip(starts, ends)))
                    self.assertGreaterEqual(starts[0], start)
                    self.assertLessEqual(ends[-1], end)

    def test_gene_table_chromosomes_agree_between_assemblies(self):
        # GSTT1 is the one documented exception: on GRCh38 it lives on an alt
        # contig. Any new mismatch is a typo in the gene table.
        df = pypgx.load_gene_table()
        mismatched = [
            r.Gene for _, r in df.iterrows()
            if common.parse_region(r.GRCh37Region)[0]
            != common.parse_region(r.GRCh38Region)[0]
        ]
        self.assertEqual(mismatched, ['GSTT1'])

    def test_gene_table_strands(self):
        self.assertEqual(set(pypgx.load_gene_table().Strand), {'+', '-'})

    def test_paralogs_are_symmetric(self):
        df = pypgx.load_gene_table()
        genes = set(df.Gene)
        for gene in df.Gene:
            paralog = pypgx.get_paralog(gene)
            if paralog:
                with self.subTest(gene=gene):
                    self.assertIn(paralog, genes)
                    self.assertEqual(pypgx.get_paralog(paralog), gene)

    def test_reference_and_default_alleles_are_legit(self):
        for gene in pypgx.list_genes():
            with self.subTest(gene=gene):
                alleles = pypgx.list_alleles(gene)
                self.assertIn(pypgx.get_ref_allele(gene), alleles)
                for assembly in ['GRCh37', 'GRCh38']:
                    self.assertIn(
                        pypgx.get_default_allele(gene, assembly=assembly),
                        alleles)

    def test_phenotypes_referenced_by_other_tables_exist(self):
        phenotypes = pypgx.load_phenotype_table()
        for table in [pypgx.load_diplotype_table(),
                      pypgx.load_equation_table()]:
            for gene, group in table.groupby('Gene'):
                with self.subTest(gene=gene):
                    known = set(phenotypes[phenotypes.Gene == gene].Phenotype)
                    self.assertFalse(set(group.Phenotype) - known)

    def test_score_genes_have_activity_scores(self):
        alleles = pypgx.load_allele_table()
        score_genes = [x for x in pypgx.list_genes() if pypgx.has_score(x)]
        self.assertEqual(score_genes, ['CYP2C9', 'CYP2D6', 'DPYD'])
        for gene in score_genes:
            with self.subTest(gene=gene):
                scores = alleles[alleles.Gene == gene].ActivityScore
                self.assertFalse(scores.isna().all())

    def test_sv_genes_all_have_a_genotyper(self):
        # genotype.call_genotypes falls back to SimpleGenotyper, which ignores
        # CNV calls entirely, for any gene that is missing from its registry.
        df = pypgx.load_gene_table()
        sv_genes = set(df[df.SV].Gene)
        self.assertEqual(sv_genes, set(SV_GENE_SAMPLES))
        self.assertEqual(sv_genes, set(pypgx.load_cnv_table().Gene))

    def test_cpic_table_shape(self):
        df = pypgx.load_cpic_table()
        self.assertIn('Gene', df.columns)
        self.assertIn('Drug', df.columns)
        self.assertFalse(df.Gene.isna().any())


########
# Core #
########

class TestCoreLookups(unittest.TestCase):
    """The plain table lookups in pypgx.api.core."""

    def test_list_genes(self):
        target = pypgx.list_genes(mode='target')
        control = pypgx.list_genes(mode='control')
        everything = pypgx.list_genes(mode='all')
        self.assertEqual(control, ['EGFR', 'RYR1', 'VDR'])
        self.assertTrue(set(target) <= set(everything))
        self.assertTrue(set(control) <= set(everything))
        self.assertGreater(len(everything), len(target))
        # Any unrecognized mode falls through to the full gene set.
        self.assertEqual(pypgx.list_genes(mode='nonsense'), everything)
        # The caller gets a list it may modify without poisoning the cache.
        target.append('MUTATED BY TEST')
        self.assertNotIn('MUTATED BY TEST', pypgx.list_genes(mode='target'))

    def test_is_target_gene(self):
        self.assertTrue(pypgx.is_target_gene('CYP2D6'))
        self.assertFalse(pypgx.is_target_gene('CYP2D7'))   # pseudogene
        self.assertFalse(pypgx.is_target_gene('EGFR'))     # control gene
        self.assertFalse(pypgx.is_target_gene('NOTAGENE'))

    def test_has_phenotype(self):
        self.assertTrue(pypgx.has_phenotype('CYP2D6'))
        self.assertFalse(pypgx.has_phenotype('CYP4F2'))

    def test_has_score(self):
        self.assertTrue(pypgx.has_score('CYP2D6'))
        self.assertFalse(pypgx.has_score('CYP2B6'))

    def test_has_sv_gene(self):
        self.assertTrue(pypgx.has_sv('CYP2D6'))
        self.assertFalse(pypgx.has_sv('CYP3A5'))

    def test_has_sv_allele(self):
        self.assertFalse(pypgx.has_sv('CYP2D6', '*1'))
        self.assertTrue(pypgx.has_sv('CYP2D6', '*5'))       # gene deletion
        self.assertTrue(pypgx.has_sv('CYP2D6', '*2x2'))     # duplication
        self.assertTrue(pypgx.has_sv('CYP2D6', '*36+*10'))  # tandem
        self.assertFalse(pypgx.has_sv('CYP2D6', 'Indeterminate'))

    def test_has_sv_warns_for_gene_without_sv_data(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            self.assertFalse(pypgx.has_sv('CYP3A5', '*1x2+*2'))
        self.assertEqual(len(caught), 1)
        self.assertIn('no SV data', str(caught[0].message))

    def test_has_sv_rejects_unknown_allele(self):
        with self.assertRaises(sdk.utils.AlleleNotFoundError):
            pypgx.has_sv('CYP2D6', '*99999')

    def test_is_legit_allele(self):
        self.assertTrue(pypgx.is_legit_allele('CYP4F2', '*2'))
        self.assertFalse(pypgx.is_legit_allele('CYP4F2', '*99999'))

    def test_get_default_allele(self):
        self.assertEqual(pypgx.get_default_allele('CYP2D6'), '*2')
        self.assertEqual(
            pypgx.get_default_allele('CYP2D6', assembly='GRCh38'), '*1')

    def test_get_ref_allele(self):
        self.assertEqual(pypgx.get_ref_allele('CYP2D6'), '*1')
        self.assertEqual(pypgx.get_ref_allele('NAT1'), '*4')

    def test_get_exons(self):
        starts = pypgx.get_exon_starts('CYP2D6')
        ends = pypgx.get_exon_ends('CYP2D6')
        self.assertEqual(starts[0], 42522500)
        self.assertEqual(ends[-1], 42526883)
        self.assertEqual(len(starts), len(ends))
        self.assertEqual(pypgx.get_exon_starts('CYP2D6',
                                               assembly='GRCh38')[0], 42126498)

    def test_get_function(self):
        self.assertEqual(pypgx.get_function('CYP2D6', '*1'), 'Normal Function')
        self.assertEqual(pypgx.get_function('CYP2D6', '*4'), 'No Function')
        self.assertEqual(pypgx.get_function('CYP2D6', '*22'),
                         'Uncertain Function')
        self.assertEqual(pypgx.get_function('UGT1A1', '*80+*37'),
                         'Decreased Function')

    def test_get_paralog(self):
        self.assertEqual(pypgx.get_paralog('CYP2D6'), 'CYP2D7')
        self.assertEqual(pypgx.get_paralog('CYP2D7'), 'CYP2D6')
        self.assertEqual(pypgx.get_paralog('CYP2B6'), 'CYP2B7')
        # A gene with no paralog gets an empty string, not NaN, because the
        # plotting code treats the result as a truth value.
        self.assertEqual(pypgx.get_paralog('CYP2E1'), '')

    def test_get_priority(self):
        self.assertEqual(pypgx.get_priority('CYP2D6', 'Normal Metabolizer'),
                         'Normal/Routine/Low Risk')
        self.assertEqual(
            pypgx.get_priority('CYP2D6', 'Ultrarapid Metabolizer'),
            'Abnormal/Priority/High Risk')
        # CYP3A5 inverts the usual mapping.
        self.assertEqual(pypgx.get_priority('CYP3A5', 'Normal Metabolizer'),
                         'Abnormal/Priority/High Risk')
        self.assertEqual(pypgx.get_priority('CYP3A5', 'Poor Metabolizer'),
                         'Normal/Routine/Low Risk')

    def test_get_region(self):
        self.assertEqual(pypgx.get_region('CYP2D6'), '22:42512500-42551883')
        self.assertEqual(pypgx.get_region('CYP2D6', assembly='GRCh38'),
                         '22:42116498-42155810')

    def test_get_score(self):
        self.assertEqual(pypgx.get_score('CYP2D6', '*1'), 1.0)
        self.assertEqual(pypgx.get_score('CYP2D6', '*4'), 0.0)
        self.assertTrue(np.isnan(pypgx.get_score('CYP2D6', '*22')))
        # A gene with no activity score system returns NaN without consulting
        # the allele table, so an unknown allele does not raise either.
        self.assertTrue(np.isnan(pypgx.get_score('CYP2B6', '*1')))
        self.assertTrue(np.isnan(pypgx.get_score('CYP2B6', '*99999')))

    def test_get_strand(self):
        self.assertEqual(pypgx.get_strand('CYP2D6'), '-')
        self.assertEqual(pypgx.get_strand('CYP1A2'), '+')

    def test_get_variant_impact(self):
        self.assertEqual(pypgx.get_variant_impact('22-42522580-C-T'), 'R497H')
        self.assertEqual(pypgx.get_variant_impact('10-96541756-T-A'),
                         'Splice Defect')
        # An intron variant has no impact, reported as an empty string rather
        # than NaN so that sort_alleles can filter on truthiness.
        self.assertEqual(pypgx.get_variant_impact('22-42524435-T-A'), '')

    def test_get_variant_impact_accepts_either_assembly(self):
        df = pypgx.load_variant_table()
        row = df[df.Impact == 'R497H'].iloc[0]
        self.assertEqual(pypgx.get_variant_impact(row.GRCh37Name),
                         pypgx.get_variant_impact(row.GRCh38Name))

    def test_get_variant_synonyms(self):
        self.assertEqual(
            pypgx.get_variant_synonyms('UGT1A1'),
            {
                '2-234668879-CAT-CATAT': '2-234668879-C-CAT',
                '2-234668879-CAT-CATATAT': '2-234668879-C-CATAT',
            })
        self.assertEqual(pypgx.get_variant_synonyms('CYP2D6'), {})

    def test_list_alleles(self):
        # The order is the table's own, not sorted, and includes the gene
        # deletion allele.
        self.assertEqual(pypgx.list_alleles('CYP4F2')[:4],
                         ['*1', '*DEL', '*2', '*3'])
        self.assertEqual(pypgx.get_ref_allele('CYP4F2'),
                         pypgx.list_alleles('CYP4F2')[0])

    def test_list_alleles_filtered_by_variants(self):
        expected = ['*4', '*6', '*7', '*13', '*19', '*20', '*26', '*34',
                    '*36', '*37', '*38']
        self.assertEqual(
            pypgx.list_alleles('CYP2B6', variants=['19-41515263-A-G']),
            expected)
        # A bare string must behave like a one-element list.
        self.assertEqual(
            pypgx.list_alleles('CYP2B6', variants='19-41515263-A-G'),
            expected)
        self.assertEqual(
            pypgx.list_alleles('CYP4F2', variants=['19-16008388-A-C']),
            ['*2', '*4'])
        self.assertEqual(
            pypgx.list_alleles('CYP4F2', variants=['19-00000000-A-C']), [])

    def test_list_functions(self):
        self.assertEqual(pypgx.list_functions('CYP4F2'),
                         ['Normal Function', 'Unknown Function'])
        self.assertTrue(set(pypgx.list_functions('CYP4F2'))
                        <= set(pypgx.list_functions()))

    def test_list_phenotypes(self):
        self.assertEqual(pypgx.list_phenotypes('CYP2D6'),
                         ['Indeterminate', 'Intermediate Metabolizer',
                          'Normal Metabolizer', 'Poor Metabolizer',
                          'Ultrarapid Metabolizer'])
        self.assertEqual(pypgx.list_phenotypes(),
                         sorted(pypgx.list_phenotypes()))

    def test_list_variants(self):
        self.assertEqual(pypgx.list_variants('CYP4F2', alleles=['*2']),
                         ['19-16008388-A-C'])
        self.assertEqual(pypgx.list_variants('CYP4F2', alleles=['*2', '*3']),
                         ['19-15990431-C-T', '19-16008388-A-C'])
        self.assertEqual(
            pypgx.list_variants('CYP4F2', alleles=['*2'], assembly='GRCh38'),
            ['19-15897578-A-C'])
        # The reference allele carries no variants.
        self.assertEqual(pypgx.list_variants('CYP4F2', alleles=['*1']), [])
        # A bare string must behave like a one-element list.
        self.assertEqual(pypgx.list_variants('CYP4F2', alleles='*2'),
                         ['19-16008388-A-C'])

    def test_list_variants_modes(self):
        core_variants = ['19-41512841-G-T', '19-41515263-A-G']
        tag_variants = ['19-41495755-T-C', '19-41496461-T-C']
        self.assertEqual(
            pypgx.list_variants('CYP2B6', alleles=['*6'], mode='core'),
            core_variants)
        self.assertEqual(
            pypgx.list_variants('CYP2B6', alleles=['*6'], mode='tag'),
            tag_variants)
        self.assertEqual(
            pypgx.list_variants('CYP2B6', alleles=['*6'], mode='all'),
            common.sort_variants(core_variants + tag_variants))

    def test_list_variants_is_coordinate_sorted_and_deduplicated(self):
        variants = pypgx.list_variants('CYP2B6', alleles=['*6', '*7'])
        self.assertEqual(len(variants), len(set(variants)))
        positions = [common.parse_variant(x)[1] for x in variants]
        self.assertEqual(positions, sorted(positions))

    def test_gene_variants_cache_is_shared(self):
        self.assertIs(core._gene_variants('CYP2D6', 'GRCh37'),
                      core._gene_variants('CYP2D6', 'GRCh37'))
        self.assertIsNot(core._gene_variants('CYP2D6', 'GRCh37'),
                         core._gene_variants('CYP2D6', 'GRCh38'))


class TestCoreErrors(unittest.TestCase):
    """Every documented exception type in pypgx.api.core."""

    def test_allele_not_found(self):
        cases = [
            lambda: pypgx.get_function('CYP2D6', '*99999'),
            lambda: pypgx.get_score('CYP2D6', '*99999'),
            lambda: pypgx.has_sv('CYP2D6', '*99999'),
            lambda: pypgx.list_variants('CYP4F2', alleles='*99999'),
            lambda: pypgx.predict_score('CYP2D6', '*99999'),
        ]
        for i, case in enumerate(cases):
            with self.subTest(case=i):
                with self.assertRaises(sdk.utils.AlleleNotFoundError):
                    case()

    def test_gene_not_found(self):
        cases = [
            lambda: pypgx.get_exon_starts('NOTAGENE'),
            lambda: pypgx.get_exon_ends('NOTAGENE'),
            lambda: pypgx.get_region('NOTAGENE'),
            lambda: pypgx.get_recommendation('codeine', 'NOTAGENE',
                                             'Normal Metabolizer'),
        ]
        for i, case in enumerate(cases):
            with self.subTest(case=i):
                with self.assertRaises(sdk.utils.GeneNotFoundError):
                    case()

    def test_phenotype_not_found(self):
        with self.assertRaises(sdk.utils.PhenotypeNotFoundError):
            pypgx.get_priority('CYP2D6', 'Not A Phenotype')
        with self.assertRaises(sdk.utils.PhenotypeNotFoundError):
            pypgx.get_recommendation('codeine', 'CYP2D6', 'Not A Phenotype')

    def test_variant_not_found(self):
        with self.assertRaises(sdk.utils.VariantNotFoundError):
            pypgx.get_variant_impact('22-42524435-T-C')

    def test_list_variants_rejects_unknown_mode(self):
        with self.assertRaises(ValueError):
            pypgx.list_variants('CYP4F2', mode='nonsense')

    def test_sort_alleles_requires_gene_for_priority(self):
        with self.assertRaises(ValueError):
            pypgx.sort_alleles(['*1'], by='priority')

    def test_not_target_gene(self):
        # The companion check in TestPypgx.test_target_gene_validation covers
        # the methods that resolve alleles; these are the rest.
        methods = {
            'build_definition_table':
                lambda g: pypgx.build_definition_table(g),
            'has_phenotype': lambda g: pypgx.has_phenotype(g),
            'has_score': lambda g: pypgx.has_score(g),
            'has_sv': lambda g: pypgx.has_sv(g),
            'get_priority': lambda g: pypgx.get_priority(
                g, 'Normal Metabolizer'),
            'get_score': lambda g: pypgx.get_score(g, '*1'),
            'get_strand': lambda g: pypgx.get_strand(g),
            'predict_phenotype': lambda g: pypgx.predict_phenotype(
                g, '*1', '*1'),
            'predict_score': lambda g: pypgx.predict_score(g, '*1'),
            'get_recommendation (gene1)': lambda g: pypgx.get_recommendation(
                'codeine', g, 'Normal Metabolizer'),
            'get_recommendation (gene2)': lambda g: pypgx.get_recommendation(
                'codeine', 'CYP2D6', 'Normal Metabolizer', g,
                'Normal Metabolizer'),
        }
        for gene in ['EGFR', 'CYP2D7']:
            for name, method in methods.items():
                with self.subTest(gene=gene, method=name):
                    with self.assertRaises(sdk.utils.NotTargetGeneError):
                        method(gene)


class TestBuildDefinitionTable(unittest.TestCase):

    def test_cyp4f2(self):
        vf = pypgx.build_definition_table('CYP4F2')
        df = vf.df
        # One row per core variant of a non-SV allele, coordinate sorted.
        self.assertEqual(list(df.POS), sorted(df.POS))
        self.assertEqual(set(df.CHROM), {'19'})
        self.assertEqual(set(df.FORMAT), {'GT'})
        self.assertEqual(set(df.REF) | set(df.ALT),
                         set(df.REF) | set(df.ALT))
        self.assertTrue(all(x.startswith('VI=') for x in df.INFO))
        # Every genotype column holds only '0' or '1'.
        for allele in vf.samples:
            self.assertTrue(set(df[allele]) <= {'0', '1'})
        # The variants listed for an allele match list_variants.
        for allele in ['*2', '*3']:
            with self.subTest(allele=allele):
                expected = pypgx.list_variants('CYP4F2', alleles=allele,
                                               mode='core')
                observed = sorted(
                    f'{r.CHROM}-{r.POS}-{r.REF}-{r.ALT}'
                    for _, r in df[df[allele] == '1'].iterrows())
                self.assertEqual(observed, sorted(expected))

    def test_assemblies_differ_only_in_position(self):
        a = pypgx.build_definition_table('CYP4F2')
        b = pypgx.build_definition_table('CYP4F2', assembly='GRCh38')
        self.assertEqual(a.samples, b.samples)
        self.assertEqual(a.df.shape, b.df.shape)
        self.assertEqual(list(a.df.ID), list(b.df.ID))
        self.assertNotEqual(list(a.df.POS), list(b.df.POS))

    def test_excludes_sv_and_variantless_alleles(self):
        # CYP2D6*5 is a gene deletion and CYP2D6*2 has no core variants on
        # GRCh37, so neither may appear as a column.
        vf = pypgx.build_definition_table('CYP2D6')
        self.assertNotIn('*5', vf.samples)
        self.assertNotIn('*2', vf.samples)
        self.assertIn('*4', vf.samples)

    def test_rejects_non_target_gene(self):
        with self.assertRaises(sdk.utils.NotTargetGeneError):
            pypgx.build_definition_table('CYP2D7')


class TestCollapseAlleles(unittest.TestCase):

    def test_subset_is_collapsed(self):
        # CYP2B6*6's core variants are a strict subset of CYP2B6*7's.
        self.assertEqual(pypgx.collapse_alleles('CYP2B6', ['*6', '*7']),
                         ['*7'])
        self.assertEqual(pypgx.collapse_alleles('CYP2B6', ['*7', '*6']),
                         ['*7'])

    def test_disjoint_alleles_survive(self):
        self.assertEqual(pypgx.collapse_alleles('CYP4F2', ['*2', '*3']),
                         ['*2', '*3'])

    def test_empty_and_single(self):
        self.assertEqual(pypgx.collapse_alleles('CYP4F2', []), [])
        self.assertEqual(pypgx.collapse_alleles('CYP4F2', ['*2']), ['*2'])

    def test_duplicates_are_left_alone(self):
        # The inner loop skips any allele equal to the one being tested, so a
        # repeated allele is never treated as a subset of itself and both
        # copies survive.
        self.assertEqual(pypgx.collapse_alleles('CYP4F2', ['*2', '*2']),
                         ['*2', '*2'])


class TestPredictScore(unittest.TestCase):

    def test_cyp2d6(self):
        cases = {
            '*1': 1.0,
            '*1x2': 2.0,
            '*1x4': 4.0,
            '*4': 0.0,
            '*4x2': 0.0,
            '*36+*10': 0.25,
            '*1x2+*4x2+*10': 2.25,
        }
        for allele, score in cases.items():
            with self.subTest(allele=allele):
                self.assertEqual(pypgx.predict_score('CYP2D6', allele), score)

    def test_uncertain_function_is_nan(self):
        self.assertTrue(np.isnan(pypgx.predict_score('CYP2D6', '*22')))
        self.assertTrue(np.isnan(pypgx.predict_score('CYP2D6', '*22x2')))

    def test_dpyd(self):
        self.assertEqual(pypgx.predict_score('DPYD', 'Reference'), 1.0)
        self.assertEqual(pypgx.predict_score('DPYD', 'c.1905+1G>A (*2A)'), 0.0)
        self.assertEqual(
            pypgx.predict_score('DPYD', 'c.295_298delTCAT (*7)'), 0.0)

    def test_gene_without_score_is_nan(self):
        self.assertTrue(np.isnan(pypgx.predict_score('CYP2B6', '*1')))
        self.assertTrue(np.isnan(pypgx.predict_score('CYP2B6', '*2')))


class TestPredictPhenotype(unittest.TestCase):

    def test_score_based_gene(self):
        self.assertEqual(pypgx.predict_phenotype('CYP2D6', '*4', '*5'),
                         'Poor Metabolizer')
        self.assertEqual(pypgx.predict_phenotype('CYP2D6', '*1', '*1x2'),
                         'Ultrarapid Metabolizer')

    def test_allele_order_does_not_matter(self):
        for gene, a, b in [('CYP2D6', '*4', '*5'),
                           ('CYP2D6', '*1', '*4'),
                           ('CACNA1S', 'Reference', 'c.520C>T')]:
            with self.subTest(gene=gene, a=a, b=b):
                self.assertEqual(pypgx.predict_phenotype(gene, a, b),
                                 pypgx.predict_phenotype(gene, b, a))

    def test_uncertain_function_is_indeterminate(self):
        self.assertEqual(pypgx.predict_phenotype('CYP2D6', '*1', '*22'),
                         'Indeterminate')

    def test_diplotype_based_gene(self):
        self.assertEqual(pypgx.predict_phenotype('CYP2B6', '*1', '*4'),
                         'Rapid Metabolizer')
        self.assertEqual(
            pypgx.predict_phenotype('CACNA1S', 'Reference', 'c.520C>T'),
            'Malignant Hyperthermia Susceptibility')

    def test_diplotype_based_gene_warns_for_unknown_allele(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            phenotype = pypgx.predict_phenotype('CACNA1S', 'Reference',
                                                'Not An Allele')
        self.assertEqual(phenotype, 'Indeterminate')
        self.assertEqual(len(caught), 1)
        self.assertIn('not found in the allele table', str(caught[0].message))

    def test_diplotype_based_gene_warns_about_either_allele(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            pypgx.predict_phenotype('CACNA1S', 'Not An Allele',
                                    'Also Not An Allele')
        self.assertEqual(len(caught), 2)

    def test_gene_without_phenotype_method(self):
        self.assertEqual(pypgx.predict_phenotype('CYP4F2', '*1', '*2'),
                         'Indeterminate')

    def test_rejects_non_target_gene(self):
        with self.assertRaises(sdk.utils.NotTargetGeneError):
            pypgx.predict_phenotype('CYP2D7', '*1', '*1')


class TestSortAlleles(unittest.TestCase):

    def test_by_priority(self):
        self.assertEqual(
            pypgx.sort_alleles(['*1', '*2', '*4', '*10'], by='priority',
                               gene='CYP2D6'),
            ['*4', '*10', '*1', '*2'])

    def test_by_priority_is_stable_across_assemblies(self):
        alleles = ['*1', '*2', '*4', '*10']
        for assembly in ['GRCh37', 'GRCh38']:
            with self.subTest(assembly=assembly):
                sorted_alleles = pypgx.sort_alleles(
                    alleles, by='priority', gene='CYP2D6', assembly=assembly)
                self.assertEqual(sorted(sorted_alleles), sorted(alleles))
                self.assertEqual(sorted_alleles[0], '*4')

    def test_by_priority_orders_by_function_first(self):
        # 'No Function' must outrank 'Normal Function' no matter how few
        # variants define the allele.
        order = pypgx.sort_alleles(['*1', '*4'], by='priority', gene='CYP2D6')
        self.assertEqual(order, ['*4', '*1'])
        self.assertEqual(
            core.FUNCTION_ORDER.index('No Function') <
            core.FUNCTION_ORDER.index('Normal Function'), True)

    def test_by_name_sorts_numerically(self):
        self.assertEqual(pypgx.sort_alleles(['*10', '*4'], by='name'),
                         ['*4', '*10'])
        self.assertEqual(
            pypgx.sort_alleles(['*1', '*2', '*4', '*10'], by='name'),
            ['*1', '*2', '*4', '*10'])

    def test_by_name_handles_structural_variation(self):
        self.assertEqual(
            pypgx.sort_alleles(['*36x2+*10', '*10', '*36+*10'], by='name'),
            ['*10', '*36+*10', '*36x2+*10'])

    def test_by_name_handles_non_star_nomenclature(self):
        self.assertEqual(
            pypgx.sort_alleles(
                ['c.557A>G', 'c.2194G>A (*6)', 'c.496A>G', 'Reference',
                 'c.1627A>G (*5)'],
                by='name'),
            ['Reference', 'c.496A>G', 'c.557A>G', 'c.1627A>G (*5)',
             'c.2194G>A (*6)'])

    def test_by_name_places_reference_first_and_indeterminate_last(self):
        self.assertEqual(
            pypgx.sort_alleles(
                ['*10', 'Indeterminate', '*1', 'Reference', '*2x2', '*XYZ'],
                by='name'),
            ['Reference', '*1', '*2x2', '*10', '*XYZ', 'Indeterminate'])

    def test_by_name_needs_no_gene(self):
        # The genotypers call sort_alleles(by='name') without a gene on every
        # single row, so this must never start requiring one.
        self.assertEqual(pypgx.sort_alleles(['*5', '*1'], by='name'),
                         ['*1', '*5'])


class TestGetRecommendation(unittest.TestCase):

    def test_single_gene_drug(self):
        self.assertEqual(
            pypgx.get_recommendation('codeine', 'CYP2D6',
                                     'Normal Metabolizer'),
            'Use codeine label recommended age- or weight-specific dosing.')

    def test_indeterminate_phenotype(self):
        # The recommendation table stores the literal string 'None' here.
        self.assertEqual(
            pypgx.get_recommendation('codeine', 'CYP2D6', 'Indeterminate'),
            'None')

    def test_two_gene_drug_is_order_independent(self):
        a = pypgx.get_recommendation('fluvastatin', 'CYP2C9',
                                     'Normal Metabolizer', 'SLCO1B1',
                                     'Normal Function')
        b = pypgx.get_recommendation('fluvastatin', 'SLCO1B1',
                                     'Normal Function', 'CYP2C9',
                                     'Normal Metabolizer')
        self.assertEqual(a, b)
        self.assertNotEqual(a, 'None')

    def test_two_gene_drug_warns_when_given_one_gene(self):
        for gene, phenotype in [('CYP2C9', 'Normal Metabolizer'),
                                ('SLCO1B1', 'Normal Function')]:
            with self.subTest(gene=gene):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter('always')
                    recommendation = pypgx.get_recommendation(
                        'fluvastatin', gene, phenotype)
                self.assertEqual(len(caught), 1)
                self.assertIn('multiple genes', str(caught[0].message))
                self.assertIn('not available', recommendation)

    def test_unknown_drug(self):
        with self.assertRaises(ValueError):
            pypgx.get_recommendation('notadrug', 'CYP2D6',
                                     'Normal Metabolizer')

    def test_gene_without_recommendation_for_drug(self):
        with self.assertRaisesRegex(ValueError, 'does not have any'):
            pypgx.get_recommendation('codeine', 'CYP3A5',
                                     'Normal Metabolizer')
        with self.assertRaisesRegex(ValueError, 'does not have any'):
            with no_warnings():
                pypgx.get_recommendation('fluvastatin', 'CYP2C9',
                                         'Normal Metabolizer', 'CYP3A5',
                                         'Normal Metabolizer')

    def test_rejects_bad_second_gene(self):
        with self.assertRaises(sdk.utils.GeneNotFoundError):
            pypgx.get_recommendation('codeine', 'CYP2D6',
                                     'Normal Metabolizer', 'NOTAGENE', 'x')
        with self.assertRaises(sdk.utils.NotTargetGeneError):
            pypgx.get_recommendation('codeine', 'CYP2D6',
                                     'Normal Metabolizer', 'CYP2D7', 'x')
        with self.assertRaises(sdk.utils.PhenotypeNotFoundError):
            pypgx.get_recommendation('codeine', 'CYP2D6',
                                     'Normal Metabolizer', 'CYP2C9', 'Nope')

    def test_every_table_row_is_reachable(self):
        # Walk the single-gene part of the recommendation table and make sure
        # each row can actually be looked up through the public method.
        df = pypgx.load_recommendation_table()
        df = df[df.Gene2 == 'None']
        checked = 0
        for _, r in df.iterrows():
            if not pypgx.is_target_gene(r.Gene1):
                continue
            if r.Phenotype1 not in pypgx.list_phenotypes(r.Gene1):
                continue
            with self.subTest(drug=r.Drug, gene=r.Gene1,
                              phenotype=r.Phenotype1):
                self.assertEqual(
                    pypgx.get_recommendation(r.Drug, r.Gene1, r.Phenotype1),
                    r.Recommendation)
            checked += 1
        self.assertGreater(checked, 100)


#######
# SDK #
#######

class TestArchive(unittest.TestCase):

    def setUp(self):
        self.metadata = {'Gene': 'CYP2D6', 'Assembly': 'GRCh37',
                         'SemanticType': 'SampleTable[Genotypes]'}
        self.data = pd.DataFrame({'Genotype': ['*1/*1', '*4/*5']},
                                 index=['A', 'B'])
        self.archive = sdk.Archive(self.metadata, self.data)

    def test_type_property(self):
        self.assertEqual(self.archive.type, 'SampleTable[Genotypes]')

    def test_copy_metadata_is_deep(self):
        copied = self.archive.copy_metadata()
        self.assertEqual(copied, self.metadata)
        self.assertIsNot(copied, self.metadata)
        copied['Gene'] = 'MUTATED BY TEST'
        self.assertEqual(self.archive.metadata['Gene'], 'CYP2D6')

    def test_check_type_accepts_str_and_list(self):
        self.assertIsNone(self.archive.check_type('SampleTable[Genotypes]'))
        self.assertIsNone(
            self.archive.check_type(['SampleTable[Alleles]',
                                     'SampleTable[Genotypes]']))

    def test_check_type_rejects_wrong_type(self):
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            self.archive.check_type('SampleTable[Alleles]')

    def test_check_type_rejects_bad_argument(self):
        with self.assertRaises(TypeError):
            self.archive.check_type(7)

    def test_check_metadata(self):
        self.assertIsNone(self.archive.check_metadata('Gene', 'CYP2D6'))
        with self.assertRaises(sdk.utils.IncorrectMetadataError):
            self.archive.check_metadata('Gene', 'CYP4F2')

    def test_sample_table_round_trip(self):
        with tempfile.TemporaryDirectory() as t:
            path = f'{t}/a.zip'
            with quiet():
                self.archive.to_file(path)
            loaded = sdk.Archive.from_file(path)
        self.assertEqual(loaded.metadata, self.metadata)
        self.assertEqual(loaded.data.index.to_list(), ['A', 'B'])
        self.assertEqual(loaded.data.Genotype.to_list(), ['*1/*1', '*4/*5'])
        self.assertIsNone(loaded.data.index.name)

    def test_sample_index_stays_a_string(self):
        # Numeric looking sample names must not be read back as integers,
        # otherwise concatenating tables in combine_results silently fails.
        archive = sdk.Archive(dict(self.metadata),
                              pd.DataFrame({'Genotype': ['*1/*1']},
                                           index=['0001']))
        with tempfile.TemporaryDirectory() as t:
            path = f'{t}/a.zip'
            with quiet():
                archive.to_file(path)
            loaded = sdk.Archive.from_file(path)
        self.assertEqual(loaded.data.index.to_list(), ['0001'])

    def test_vcf_frame_round_trip(self):
        archive = sdk.Archive.from_file('test-data/CYP4F2-GRCh37.zip')
        self.assertEqual(archive.type, 'VcfFrame[Consolidated]')
        with tempfile.TemporaryDirectory() as t:
            path = f'{t}/a.zip'
            with quiet():
                archive.to_file(path)
            loaded = sdk.Archive.from_file(path)
        self.assertEqual(loaded.metadata, archive.metadata)
        self.assertEqual(loaded.data.samples, archive.data.samples)
        self.assertEqual(loaded.data.df.POS.to_list(),
                         archive.data.df.POS.to_list())

    def test_cov_frame_round_trip(self):
        frame = pd.DataFrame({'Chromosome': ['1', '1'],
                              'Position': [100, 200],
                              'A': [1.0, 2.0]})
        archive = sdk.Archive(
            {'Gene': 'GSTM1', 'Assembly': 'GRCh37', 'Platform': 'WGS',
             'Control': 'VDR', 'Samples': 'None',
             'SemanticType': 'CovFrame[CopyNumber]'},
            pycov.CovFrame(frame))
        with tempfile.TemporaryDirectory() as t:
            path = f'{t}/a.zip'
            with quiet():
                archive.to_file(path)
            loaded = sdk.Archive.from_file(path)
        self.assertEqual(loaded.metadata, archive.metadata)
        self.assertEqual(loaded.data.samples, ['A'])
        self.assertEqual(loaded.data.df.Position.to_list(), [100, 200])

    def test_to_file_reports_the_semantic_type(self):
        with tempfile.TemporaryDirectory() as t:
            with quiet() as buffer:
                self.archive.to_file(f'{t}/a.zip')
            self.assertIn('SampleTable[Genotypes]', buffer.getvalue())

    def test_to_file_writes_one_directory(self):
        with tempfile.TemporaryDirectory() as t:
            path = f'{t}/myarchive.zip'
            with quiet():
                self.archive.to_file(path)
            names = [x.filename for x in zipfile.ZipFile(path).filelist]
        self.assertEqual(len(names), 2)
        self.assertTrue(all(x.count('/') == 1 for x in names))

    def test_unknown_semantic_type_on_write(self):
        archive = sdk.Archive({'SemanticType': 'Nonsense'}, None)
        with tempfile.TemporaryDirectory() as t:
            with self.assertRaises(sdk.utils.SemanticTypeNotFoundError):
                archive.to_file(f'{t}/a.zip')

    def test_unknown_semantic_type_on_read(self):
        with tempfile.TemporaryDirectory() as t:
            os.mkdir(f'{t}/a')
            with open(f'{t}/a/metadata.txt', 'w') as f:
                f.write('SemanticType=Nonsense\n')
            sdk.utils.zipdir(f'{t}/a', f'{t}/a.zip')
            with self.assertRaises(sdk.utils.SemanticTypeNotFoundError):
                sdk.Archive.from_file(f'{t}/a.zip')


class TestSdkUtils(unittest.TestCase):

    def test_compare_metadata_accepts_matching_archives(self):
        a = sdk.Archive({'SemanticType': 'X', 'Gene': 'CYP2D6'}, None)
        b = sdk.Archive({'SemanticType': 'Y', 'Gene': 'CYP2D6'}, None)
        self.assertIsNone(sdk.compare_metadata('Gene', a, b))

    def test_compare_metadata_rejects_mismatch(self):
        a = sdk.Archive({'SemanticType': 'X', 'Gene': 'CYP2D6'}, None)
        b = sdk.Archive({'SemanticType': 'Y', 'Gene': 'CYP4F2'}, None)
        with self.assertRaises(sdk.utils.IncorrectMetadataError):
            sdk.compare_metadata('Gene', a, b)

    def test_compare_metadata_needs_two_archives(self):
        a = sdk.Archive({'SemanticType': 'X', 'Gene': 'CYP2D6'}, None)
        with self.assertRaises(ValueError):
            sdk.compare_metadata('Gene', a)

    def test_zipdir(self):
        with tempfile.TemporaryDirectory() as t:
            source = f'{t}/payload'
            os.mkdir(source)
            os.mkdir(f'{source}/nested')
            with open(f'{source}/a.txt', 'w') as f:
                f.write('a')
            with open(f'{source}/nested/b.txt', 'w') as f:
                f.write('b')
            # .DS_Store must never be archived.
            with open(f'{source}/.DS_Store', 'w') as f:
                f.write('junk')
            sdk.utils.zipdir(source, f'{t}/out.zip')
            names = sorted(
                x.filename for x in zipfile.ZipFile(f'{t}/out.zip').filelist)
        self.assertEqual(names, ['payload/a.txt', 'payload/nested/b.txt'])

    def test_get_bundle_path_uses_environment_variable(self):
        original = os.environ.get('PYPGX_BUNDLE')
        try:
            with tempfile.TemporaryDirectory() as t:
                os.environ['PYPGX_BUNDLE'] = t
                self.assertEqual(sdk.get_bundle_path(), t)
        finally:
            if original is None:
                os.environ.pop('PYPGX_BUNDLE', None)
            else:
                os.environ['PYPGX_BUNDLE'] = original

    def test_get_bundle_path_raises_when_missing(self):
        original = os.environ.get('PYPGX_BUNDLE')
        try:
            os.environ['PYPGX_BUNDLE'] = '/no/such/pypgx-bundle'
            with self.assertRaises(sdk.utils.BundleNotFoundError):
                sdk.get_bundle_path()
        finally:
            if original is None:
                os.environ.pop('PYPGX_BUNDLE', None)
            else:
                os.environ['PYPGX_BUNDLE'] = original

    def _copy_number_pair(self, directory):
        chrom, start, _ = common.parse_region(pypgx.get_region(CN_GENE))
        positions = list(range(start, start + 500, 50))
        metadata = {
            'Gene': CN_GENE,
            'Assembly': 'GRCh37',
            'Platform': 'WGS',
            'Control': 'VDR',
            'Samples': 'None',
            'SemanticType': 'CovFrame[CopyNumber]',
        }
        target = sdk.Archive(dict(metadata), pycov.CovFrame(pd.DataFrame(
            {'Chromosome': chrom, 'Position': positions,
             'A': np.full(len(positions), 2.0),
             'B': np.full(len(positions), 2.0)})))
        source = sdk.Archive(dict(metadata), pycov.CovFrame(pd.DataFrame(
            {'Chromosome': chrom, 'Position': positions,
             'C': np.concatenate([np.full(len(positions) // 2, 1.0),
                                  np.full(len(positions)
                                          - len(positions) // 2, 0.0)])})))
        with quiet():
            target.to_file(f'{directory}/target.zip')
            source.to_file(f'{directory}/source.zip')
        return f'{directory}/target.zip', f'{directory}/source.zip'

    def test_simulate_copy_number(self):
        with tempfile.TemporaryDirectory() as t:
            target, source = self._copy_number_pair(t)
            result = sdk.simulate_copy_number(target, source, 'C',
                                              'WholeDel1', n=3)
        self.assertEqual(result.type, 'CovFrame[CopyNumber]')
        self.assertEqual(result.data.samples,
                         ['A', 'B', 'C', 'WholeDel1_1', 'WholeDel1_2',
                          'WholeDel1_3'])
        # Zero copy number must stay exactly zero; noise is never added there.
        for name in ['WholeDel1_1', 'WholeDel1_2', 'WholeDel1_3']:
            with self.subTest(sample=name):
                simulated = result.data.df[name]
                self.assertTrue((simulated >= 0).all())
                self.assertTrue((simulated[result.data.df.C == 0] == 0).all())

    def test_simulate_copy_number_zero_samples(self):
        with tempfile.TemporaryDirectory() as t:
            target, source = self._copy_number_pair(t)
            result = sdk.simulate_copy_number(target, source, 'C',
                                              'WholeDel1', n=0)
        self.assertEqual(result.data.samples, ['A', 'B', 'C'])

    def test_simulate_copy_number_avoids_name_collisions(self):
        with tempfile.TemporaryDirectory() as t:
            target, source = self._copy_number_pair(t)
            once = sdk.simulate_copy_number(target, source, 'C', 'WholeDel1',
                                            n=1)
            with quiet():
                once.to_file(f'{t}/once.zip')
            twice = sdk.simulate_copy_number(f'{t}/once.zip', source, 'C',
                                             'WholeDel1', n=1)
        self.assertEqual(twice.data.samples,
                         ['A', 'B', 'C', 'WholeDel1_1', 'WholeDel1_2'])

    def test_add_cn_samples(self):
        with tempfile.TemporaryDirectory() as t:
            target, source = self._copy_number_pair(t)
            result = sdk.add_cn_samples(target, source, ['C'])
        self.assertEqual(result.data.samples, ['A', 'B', 'C'])

    def test_add_cn_samples_rejects_mismatched_assembly(self):
        with tempfile.TemporaryDirectory() as t:
            target, source = self._copy_number_pair(t)
            archive = sdk.Archive.from_file(source)
            archive.metadata['Assembly'] = 'GRCh38'
            with quiet():
                archive.to_file(f'{t}/other.zip')
            with self.assertRaises(sdk.utils.IncorrectMetadataError):
                sdk.add_cn_samples(target, f'{t}/other.zip', ['C'])


############
# Genotype #
############

class TestGenotype(unittest.TestCase):
    """The per-gene genotypers in pypgx.api.genotype."""

    # A sample whose second haplotype carries a core variant at high allele
    # fraction, which _call_duplication reads as the duplicated haplotype.
    HIGH = '*4:22-42524947-C-T:0.9;*1:default;'
    LOW = '*4:22-42524947-C-T:0.3;*1:default;'

    def test_simple_genotyper(self):
        # A gene with no SV never consults CNV calls.
        self.assertEqual(
            call_one('CYP3A5', '*1;', '*3;', '*3:7-99270539-T-C:0.5;'),
            '*1/*3')

    def test_genotype_is_sorted_by_name(self):
        self.assertEqual(call_one('CYP2D6', '*10;', '*4;', self.HIGH,
                                  'Normal'),
                         '*4/*10')
        self.assertEqual(call_one('CYP2D6', '*4;', '*10;', self.HIGH,
                                  'Normal'),
                         '*4/*10')

    def test_only_the_first_candidate_of_each_haplotype_is_used(self):
        # Haplotype columns are ';'-delimited candidate lists ordered by
        # priority; the genotypers take the first entry of each.
        self.assertEqual(
            call_one('CYP2D6', '*4;*10;', '*1;*2;', self.HIGH, 'Normal'),
            '*1/*4')

    def test_assume_normal_when_cnv_calls_are_missing(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            alleles = alleles_archive(
                'CYP2D6', {'S': ['*1;', '*4;', ';', self.HIGH]})
            archive = pypgx.call_genotypes(alleles=alleles)
        self.assertEqual(archive.data.Genotype['S'], '*1/*4')
        self.assertEqual(len(caught), 1)
        self.assertIn('did not provide CNV calls', str(caught[0].message))

    def test_cyp2d6_simple_cnvs(self):
        cases = {
            'Normal': '*1/*4',
            'AssumeNormal': '*1/*4',
            'ParalogPartialDel1': '*1/*4',
            'WholeDel1': '*4/*5',
            'WholeDel1Hom': '*5/*5',
            'WholeDup1': '*1/*4x2',
            'WholeMultip1': '*1/*4x3',
            'WholeDel1+Tandem3': '*5/*13+*1',
            'Unknown1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(
                    call_one('CYP2D6', '*1;', '*4;', self.HIGH, cnv),
                    expected)

    def test_cyp2d6_tandems(self):
        # Tandem arrangements are only callable when the linked allele is
        # among the candidates for one of the haplotypes.
        star4 = '*4:22-42524947-C-T:0.9;*1:default;'
        star10 = '*10:22-42523943-A-G:0.9;*1:default;'
        cases = [
            ('Tandem1A', '*1;', '*4;', star4, '*1/*68+*4'),
            ('Tandem1B', '*1;', '*4;', star4, '*1/*68x2+*4'),
            ('Tandem1A', '*1;', '*1;', '*1:default;', 'Indeterminate'),
            ('Tandem2A', '*1;', '*10;', star10, '*1/*36+*10'),
            ('Tandem2B', '*1;', '*10;', star10, '*1/*36x2+*10'),
            ('Tandem2C', '*1;', '*10;', star10, '*1/*36x3+*10'),
            ('Tandem2A', '*1;', '*4;', star4, 'Indeterminate'),
            ('Tandem3', '*1;', '*4;', star4, '*4/*13+*1'),
            ('Tandem3', '*4;', '*4;', star4, 'Indeterminate'),
            ('WholeDel1+Tandem1A', '*1;', '*4;', star4, '*5/*68+*4'),
            ('WholeDel1+Tandem1A', '*1;', '*1;', '*1:default;',
             'Indeterminate'),
            ('WholeDup1+Tandem1A', '*1;', '*4;', star4, '*1x2/*68+*4'),
        ]
        for cnv, h1, h2, variant_data, expected in cases:
            with self.subTest(cnv=cnv, haplotypes=(h1, h2)):
                self.assertEqual(call_one('CYP2D6', h1, h2, variant_data, cnv),
                                 expected)

    def test_tandem_is_homozygous_when_both_haplotypes_carry_the_allele(self):
        star4 = '*4:22-42524947-C-T:0.9;*1:default;'
        self.assertEqual(
            call_one('CYP2D6', '*4;', '*4;', star4, 'Tandem1A'), '*4/*68+*4')
        self.assertEqual(
            call_one('CYP2D6', '*4;', '*4;', star4, 'Tandem1B'),
            '*68+*4/*68+*4')

    def test_call_duplication_branches(self):
        high_both = ('*4:22-42524947-C-T:0.9;'
                     '*10:22-42523943-A-G:0.9;')
        low_both = ('*4:22-42524947-C-T:0.3;'
                    '*10:22-42523943-A-G:0.3;')
        mixed = ('*4:22-42524947-C-T:0.9;'
                 '*10:22-42523943-A-G:0.3;')
        cases = [
            # Same allele on both haplotypes.
            ('*4;', '*4;', self.HIGH, '*4/*4x2'),
            # One haplotype has variant data, the other defaulted.
            ('*4;', '*1;', self.HIGH, '*1/*4x2'),
            ('*1;', '*4;', self.HIGH, '*1/*4x2'),
            # Both have data and the first allele also appears in haplotype 2.
            ('*4;*10;', '*10;*4;', high_both, '*4/*10x2'),
            # Only the first haplotype clears the 0.5 fraction threshold.
            ('*4;', '*10;', mixed, '*4x2/*10'),
            # Neither clears it.
            ('*4;', '*10;', low_both, 'Indeterminate'),
            # Both defaulted.
            ('*1;', '*1;', '*1:default;', '*1/*1x2'),
        ]
        for h1, h2, variant_data, expected in cases:
            with self.subTest(haplotypes=(h1, h2)):
                self.assertEqual(
                    call_one('CYP2D6', h1, h2, variant_data, 'WholeDup1'),
                    expected)

    def test_call_multiplication_branches(self):
        high_both = ('*4:22-42524947-C-T:0.9;'
                     '*10:22-42523943-A-G:0.9;')
        cases = [
            ('*4;', '*4;', self.HIGH, '*4/*4x3'),
            ('*4;', '*1;', self.HIGH, '*1/*4x3'),
            ('*1;', '*1;', '*1:default;', '*1/*1x3'),
            # Multiplication has no 'allele also seen on the other haplotype'
            # fallback, so two distinct high-fraction alleles are ambiguous.
            ('*4;*10;', '*10;*4;', high_both, 'Indeterminate'),
        ]
        for h1, h2, variant_data, expected in cases:
            with self.subTest(haplotypes=(h1, h2)):
                self.assertEqual(
                    call_one('CYP2D6', h1, h2, variant_data, 'WholeMultip1'),
                    expected)

    def test_duplication_threshold_is_stricter_for_multiplication(self):
        # 0.55 clears duplication's 0.5 bar but not multiplication's 0.6 bar,
        # so the same row is callable as a duplication and ambiguous as a
        # multiplication.
        variant_data = ('*4:22-42524947-C-T:0.55;'
                        '*10:22-42523943-A-G:0.3;')
        self.assertEqual(
            call_one('CYP2D6', '*4;', '*10;', variant_data, 'WholeDup1'),
            '*4x2/*10')
        self.assertEqual(
            call_one('CYP2D6', '*4;', '*10;', variant_data, 'WholeMultip1'),
            'Indeterminate')

    def test_cyp2a6(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['CYP2A6']
        cases = {
            'Normal': '*1/*2',
            'AssumeNormal': '*1/*2',
            'ParalogWholeDup1': '*1/*2',
            'ParalogWholeDel1': '*1/*2',
            'WholeDel1': '*2/*4',
            'WholeDel2': '*2/*4',
            'WholeDel3': '*2/*4',
            'WholeDel1Hom': '*4/*4',
            'WholeDel2Hom': '*4/*4',
            'Hybrid2': '*2/*12',
            'Hybrid2Hom': '*12/*12',
            'Hybrid3': '*2/*34',
            'WholeDup1': '*1/*2x2',
            'WholeDup2': '*1/*2x2',
            'WholeDup3': '*1/*2x2',
            'Hybrid1': 'Indeterminate',
            'Unknown1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(call_one('CYP2A6', h1, h2, variant_data, cnv),
                                 expected)

    def test_cyp2b6(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['CYP2B6']
        cases = {
            'Normal': '*1/*6',
            'AssumeNormal': '*1/*6',
            'Hybrid1': '*6/*29',
            'WholeDup1': '*1/*6x2',
            'Tandem1': 'Indeterminate',
            'PartialDup1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(call_one('CYP2B6', h1, h2, variant_data, cnv),
                                 expected)

    def test_cyp2e1(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['CYP2E1']
        cases = {
            'Normal': '*1/*7',
            'AssumeNormal': '*1/*7',
            'PartialDup1': '*1/*S1',
            'PartialDup1Hom': '*S1/*S1',
            'WholeDup1': '*1/*7x2',
            'WholeDup2': '*1/*7x2',
            'WholeMultip1': '*1/*7x3',
            'WholeDel1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(call_one('CYP2E1', h1, h2, variant_data, cnv),
                                 expected)
        # *S1 needs *7 on one of the haplotypes.
        self.assertEqual(
            call_one('CYP2E1', '*1;', '*1;', '*1:default;', 'PartialDup1'),
            'Indeterminate')

    def test_cyp4f2(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['CYP4F2']
        self.assertEqual(call_one('CYP4F2', h1, h2, variant_data, 'Normal'),
                         '*1/*3')
        self.assertEqual(call_one('CYP4F2', h1, h2, variant_data,
                                  'WholeDel1'),
                         '*3/*DEL')
        self.assertEqual(call_one('CYP4F2', h1, h2, variant_data, 'Unknown'),
                         'Indeterminate')

    def test_g6pd(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['G6PD']
        self.assertEqual(call_one('G6PD', h1, h2, variant_data, 'Female'),
                         'A/B (reference)')
        self.assertEqual(call_one('G6PD', h1, h2, variant_data, 'Male'),
                         'A/MALE')
        self.assertEqual(call_one('G6PD', h1, h2, variant_data, 'Normal'),
                         'Indeterminate')

    def test_gstm1(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['GSTM1']
        cases = {
            'Normal': '*A/*B',
            'AssumeNormal': '*A/*B',
            'NoncodingDel1': '*A/*B',
            'WholeDel1': '*0/*B',
            'WholeDel2': '*0/*B',
            'WholeDel1+NoncodingDel1': '*0/*B',
            'WholeDel1Hom': '*0/*0',
            'WholeDel1+WholeDel2': '*0/*0',
            'WholeDup1': '*A/*Bx2',
            'PartialDup1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(call_one('GSTM1', h1, h2, variant_data, cnv),
                                 expected)

    def test_gstt1_ignores_haplotypes(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['GSTT1']
        cases = {
            'Normal': '*A/*A',
            'AssumeNormal': '*A/*A',
            'WholeDel1': '*0/*A',
            'WholeDel1Hom': '*0/*0',
            'Unknown': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(call_one('GSTT1', h1, h2, variant_data, cnv),
                                 expected)

    def test_slc22a2(self):
        linked = SV_GENE_SAMPLES['SLC22A2']
        plain = ('*1;', '*2;', '*2:6-160637796-C-T:0.9;*1:default;')
        cases = [
            (linked, 'Normal', '*3/*K432Q'),
            (linked, 'NoncodingDel1', '*3/*S1'),
            (linked, 'NoncodingDel1Hom', '*S1/*S1'),
            (linked, 'PartialDel1', '*S2/*K432Q'),
            (linked, 'NoncodingDel1+PartialDel1', '*S1/*S2'),
            (linked, 'PartialDup1', 'Indeterminate'),
            # Without the linked alleles the structural calls are ambiguous.
            (plain, 'NoncodingDel1', 'Indeterminate'),
            (plain, 'PartialDel1', 'Indeterminate'),
            (plain, 'NoncodingDel1+PartialDel1', 'Indeterminate'),
            # The homozygous noncoding deletion needs no haplotype support.
            (plain, 'NoncodingDel1Hom', '*S1/*S1'),
        ]
        for (h1, h2, variant_data), cnv, expected in cases:
            with self.subTest(cnv=cnv, haplotypes=(h1, h2)):
                self.assertEqual(
                    call_one('SLC22A2', h1, h2, variant_data, cnv), expected)

    def test_sult1a1(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['SULT1A1']
        cases = {
            'Normal': '*1/*2',
            'AssumeNormal': '*1/*2',
            'WholeDel1': '*2/*DEL',
            'WholeDel1Hom': '*DEL/*DEL',
            'WholeDup1': '*1/*2x2',
            'WholeMultip1': '*1/*2x3',
            'WholeMultip2': 'Indeterminate',
            'Unknown1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(
                    call_one('SULT1A1', h1, h2, variant_data, cnv), expected)

    def test_ugt1a4(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['UGT1A4']
        cases = {
            'Normal': '*1/*2',
            'AssumeNormal': '*1/*2',
            'NoncodingDel1': '*2/*S1',
            'NoncodingDel1Hom': '*S1/*S1',
            'NoncodingDel2': '*2/*S2',
            'NoncodingDup1': '*2/*S3',
            'PartialDup1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(
                    call_one('UGT1A4', h1, h2, variant_data, cnv), expected)
        # The linked allele for UGT1A4 is *1, so a sample without it cannot be
        # resolved.
        self.assertEqual(
            call_one('UGT1A4', '*2;', '*3A;',
                     '*2:2-234627536-T-G:0.9;*3A:default;', 'NoncodingDel1'),
            'Indeterminate')

    def test_ugt2b15(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['UGT2B15']
        cases = {
            'Normal': '*1/*2',
            'AssumeNormal': '*1/*2',
            'WholeDel1': '*1/*S4',
            'PartialDel1': '*1/*S1',
            'PartialDel2': '*1/*S2',
            'PartialDel3': '*1/*S3',
            'WholeDup1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(
                    call_one('UGT2B15', h1, h2, variant_data, cnv), expected)

    def test_ugt2b17_ignores_haplotypes(self):
        h1, h2, variant_data = SV_GENE_SAMPLES['UGT2B17']
        cases = {
            'Normal': '*1/*1',
            'AssumeNormal': '*1/*1',
            'WholeDel1': '*1/*2',
            'WholeDel1Hom': '*2/*2',
            'PartialDel2': '*1/*S2',
            'PartialDel3': '*1/*S3',
            'WholeDel1+PartialDel1': '*2/*S1',
            'WholeDel1+PartialDel2': '*2/*S2',
            'WholeDel1+PartialDel3': '*2/*S3',
            'PartialDup1': 'Indeterminate',
        }
        for cnv, expected in cases.items():
            with self.subTest(cnv=cnv):
                self.assertEqual(
                    call_one('UGT2B17', h1, h2, variant_data, cnv), expected)

    def test_every_cnv_in_the_table_produces_a_well_formed_call(self):
        # A new CNV name must never make a genotyper raise. The worst it may
        # do is fall through to 'Indeterminate'.
        table = pypgx.load_cnv_table()
        for gene, group in table.groupby('Gene', sort=False):
            h1, h2, variant_data = SV_GENE_SAMPLES[gene]
            for name in group.Name:
                with self.subTest(gene=gene, cnv=name):
                    result = call_one(gene, h1, h2, variant_data, name)
                    self.assertTrue(
                        result == 'Indeterminate'
                        or len(result.split('/')) == 2,
                        msg=f'malformed genotype: {result}')

    def test_call_genotypes_metadata(self):
        alleles = alleles_archive('CYP2D6',
                                  {'S': ['*1;', '*4;', ';', self.HIGH]})
        calls = cnv_archive('CYP2D6', {'S': 'Normal'})
        archive = pypgx.call_genotypes(alleles=alleles, cnv_calls=calls)
        self.assertEqual(archive.type, 'SampleTable[Genotypes]')
        self.assertEqual(archive.metadata['Gene'], 'CYP2D6')
        self.assertEqual(archive.metadata['Assembly'], 'GRCh37')
        self.assertEqual(archive.data.columns.to_list(), ['Genotype'])

    def test_call_genotypes_from_cnv_calls_only(self):
        # GSTT1 and UGT2B17 have no star alleles defined by SNVs/indels, so a
        # caller may legitimately supply CNV calls alone.
        for gene, expected in [('GSTT1', '*0/*A'), ('UGT2B17', '*1/*2')]:
            with self.subTest(gene=gene):
                calls = cnv_archive(gene, {'S': 'WholeDel1'})
                archive = pypgx.call_genotypes(cnv_calls=calls)
                self.assertEqual(archive.data.Genotype['S'], expected)
                self.assertEqual(archive.metadata['Gene'], gene)

    @unittest.expectedFailure
    def test_call_genotypes_from_cnv_calls_only_for_a_gene_with_variants(
            self):
        # KNOWN DEFECT. call_genotypes documents SampleTable[CNVCalls] alone
        # as a valid input and run_ngs_pipeline leaves `variants` optional,
        # but every genotyper except GSTT1Genotyper and UGT2B17Genotyper
        # reads r.Haplotype1[0] unconditionally, so the call raises
        # AttributeError instead of returning a genotype. When this starts
        # passing, drop the expectedFailure decorator.
        calls = cnv_archive('GSTM1', {'S': 'WholeDel1Hom'})
        archive = pypgx.call_genotypes(cnv_calls=calls)
        self.assertEqual(archive.data.Genotype['S'], '*0/*0')

    def test_call_genotypes_requires_an_input(self):
        with self.assertRaises(ValueError):
            pypgx.call_genotypes()

    def test_call_genotypes_rejects_mismatched_genes(self):
        alleles = alleles_archive('CYP4F2',
                                  {'S': ['*1;', '*2;', ';', '*1:default;']})
        calls = cnv_archive('CYP2D6', {'S': 'Normal'})
        with self.assertRaisesRegex(ValueError, 'two different target genes'):
            pypgx.call_genotypes(alleles=alleles, cnv_calls=calls)

    def test_call_genotypes_rejects_mismatched_samples(self):
        alleles = alleles_archive('CYP4F2',
                                  {'A': ['*1;', '*2;', ';', '*1:default;']})
        calls = cnv_archive('CYP4F2', {'B': 'Normal'})
        with self.assertRaisesRegex(ValueError, 'different samples'):
            pypgx.call_genotypes(alleles=alleles, cnv_calls=calls)

    def test_call_genotypes_rejects_wrong_semantic_types(self):
        calls = cnv_archive('CYP4F2', {'S': 'Normal'})
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            pypgx.call_genotypes(alleles=calls)
        alleles = alleles_archive('CYP4F2',
                                  {'S': ['*1;', '*2;', ';', '*1:default;']})
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            pypgx.call_genotypes(cnv_calls=alleles)

    def test_call_genotypes_reads_an_archive_file(self):
        with tempfile.TemporaryDirectory() as t:
            alleles = alleles_archive('CYP2D6',
                                      {'S': ['*1;', '*4;', ';', self.HIGH]})
            calls = cnv_archive('CYP2D6', {'S': 'Normal'})
            with quiet():
                alleles.to_file(f'{t}/alleles.zip')
                calls.to_file(f'{t}/cnv.zip')
            archive = pypgx.call_genotypes(alleles=f'{t}/alleles.zip',
                                           cnv_calls=f'{t}/cnv.zip')
        self.assertEqual(archive.data.Genotype['S'], '*1/*4')

    def test_linked_allele_branches_are_symmetric(self):
        # Every structural call that needs a linked allele has three
        # branches: the allele on both haplotypes, on the first only, and on
        # the second only. The tests above always put it on the second, so
        # these cover the other two.
        star4 = '*4:22-42524947-C-T:0.9;*1:default;'
        star10 = '*10:22-42523943-A-G:0.9;*1:default;'
        cases = [
            # gene, cnv, haplotype1, haplotype2, variant data, expected
            ('CYP2D6', 'Tandem1A', '*4;', '*1;', star4, '*1/*68+*4'),
            ('CYP2D6', 'Tandem1B', '*4;', '*1;', star4, '*1/*68x2+*4'),
            ('CYP2D6', 'Tandem1B', '*1;', '*1;', '*1:default;',
             'Indeterminate'),
            ('CYP2D6', 'Tandem2A', '*10;', '*1;', star10, '*1/*36+*10'),
            ('CYP2D6', 'Tandem2A', '*10;', '*10;', star10, '*10/*36+*10'),
            ('CYP2D6', 'Tandem2B', '*10;', '*1;', star10, '*1/*36x2+*10'),
            ('CYP2D6', 'Tandem2B', '*10;', '*10;', star10,
             '*36+*10/*36+*10'),
            ('CYP2D6', 'Tandem2C', '*10;', '*1;', star10, '*1/*36x3+*10'),
            ('CYP2D6', 'Tandem2C', '*10;', '*10;', star10,
             '*36+*10/*36x2+*10'),
            ('CYP2D6', 'Tandem3', '*1;', '*1;', '*1:default;', '*1/*13+*1'),
            ('CYP2D6', 'Tandem3', '*1;', '*4;', star4, '*4/*13+*1'),
            ('CYP2D6', 'Tandem3', '*4;', '*1;', star4, '*4/*13+*1'),
            ('CYP2D6', 'WholeDup1+Tandem1A', '*4;', '*1;', star4,
             '*1x2/*68+*4'),
            ('CYP2D6', 'WholeDup1+Tandem1A', '*4;', '*4;', star4,
             '*4x2/*68+*4'),
            ('CYP2D6', 'WholeDup1+Tandem1A', '*1;', '*1;', '*1:default;',
             'Indeterminate'),
            ('CYP2E1', 'PartialDup1', '*7;', '*1;',
             '*7:10-135340308-C-T:0.9;*1:default;', '*1/*S1'),
            ('CYP2E1', 'PartialDup1', '*7;', '*7;',
             '*7:10-135340308-C-T:0.9;', '*7/*S1'),
            ('SLC22A2', 'NoncodingDel1', '*K432Q;', '*1;',
             '*K432Q:6-160670285-G-C:0.9;*1:default;', '*1/*S1'),
            ('SLC22A2', 'NoncodingDel1', '*K432Q;', '*K432Q;',
             '*K432Q:6-160670285-G-C:0.9;', '*S1/*K432Q'),
            ('SLC22A2', 'NoncodingDel1', '*1;', '*K432Q;',
             '*K432Q:6-160670285-G-C:0.9;*1:default;', '*1/*S1'),
            ('SLC22A2', 'PartialDel1', '*3;', '*1;',
             '*3:6-160670285-G-C:0.9;*1:default;', '*1/*S2'),
            ('SLC22A2', 'PartialDel1', '*3;', '*3;',
             '*3:6-160670285-G-C:0.9;', '*3/*S2'),
            ('UGT1A4', 'NoncodingDel1', '*1;', '*1;', '*1:default;',
             '*1/*S1'),
            ('UGT1A4', 'NoncodingDel2', '*1;', '*1;', '*1:default;',
             '*1/*S2'),
            ('UGT1A4', 'NoncodingDup1', '*1;', '*1;', '*1:default;',
             '*1/*S3'),
        ]
        for gene, cnv, h1, h2, variant_data, expected in cases:
            with self.subTest(gene=gene, cnv=cnv, haplotypes=(h1, h2)):
                self.assertEqual(call_one(gene, h1, h2, variant_data, cnv),
                                 expected)

    def test_duplication_ambiguity(self):
        # Two different high-fraction alleles with no overlap between the
        # candidate lists cannot be resolved.
        variant_data = ('*4:22-42524947-C-T:0.9;'
                        '*10:22-42523943-A-G:0.9;')
        self.assertEqual(
            call_one('CYP2D6', '*4;', '*10;', variant_data, 'WholeDup1'),
            'Indeterminate')
        # Unless the second allele also appears among the first haplotype's
        # candidates.
        self.assertEqual(
            call_one('CYP2D6', '*4;*10;', '*10;', variant_data, 'WholeDup1'),
            '*4x2/*10')

    def test_duplication_uses_the_higher_fraction_haplotype(self):
        self.assertEqual(
            call_one('CYP2D6', '*4;', '*10;',
                     '*4:22-42524947-C-T:0.3;*10:22-42523943-A-G:0.9;',
                     'WholeDup1'),
            '*4/*10x2')

    def test_multiplication_uses_the_higher_fraction_haplotype(self):
        self.assertEqual(
            call_one('CYP2D6', '*4;', '*10;',
                     '*4:22-42524947-C-T:0.9;*10:22-42523943-A-G:0.3;',
                     'WholeMultip1'),
            '*4x3/*10')
        self.assertEqual(
            call_one('CYP2D6', '*4;', '*10;',
                     '*4:22-42524947-C-T:0.3;*10:22-42523943-A-G:0.9;',
                     'WholeMultip1'),
            '*4/*10x3')

    def test_private_callers_are_pure_functions_of_a_row(self):
        row = pd.Series({
            'Haplotype1': ['*4'],
            'Haplotype2': ['*1'],
            'VariantData': {'*4': [['22-42524947-C-T'], [0.9]], '*1': []},
        })
        self.assertEqual(genotype._call_duplication(row), ['*1', '*4x2'])
        self.assertEqual(genotype._call_multiplication(row), ['*1', '*4x3'])
        self.assertEqual(
            genotype._call_linked_allele(row, '*1', '*S1'), ['*4', '*S1'])
        self.assertEqual(
            genotype._call_linked_allele(row, '*99', '*S1'), ['Indeterminate'])


#########
# Utils #
#########

class TestImportVariants(unittest.TestCase):

    def test_phased_input_is_consolidated(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0|1:15,15:30'),
                        (16008388, 'A', 'C', '1|0:15,15:30')])
        archive = utils.import_variants('CYP4F2', vf)
        self.assertEqual(archive.type, 'VcfFrame[Consolidated]')
        self.assertEqual(archive.metadata,
                         {'Platform': 'WGS', 'Gene': 'CYP4F2',
                          'Assembly': 'GRCh37',
                          'SemanticType': 'VcfFrame[Consolidated]'})

    def test_unphased_input_is_imported(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0/1:15,15:30')])
        archive = utils.import_variants('CYP4F2', vf)
        self.assertEqual(archive.type, 'VcfFrame[Imported]')

    def test_allele_fraction_is_added(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0/1:15,45:60')])
        archive = utils.import_variants('CYP4F2', vf)
        self.assertEqual(set(archive.data.df.FORMAT), {'GT:AD:DP:AF'})
        self.assertAlmostEqual(archive.data.get_af('A', '19-15990431-C-T'),
                               0.75)

    def test_region_is_sliced(self):
        # 1 is far outside the CYP4F2 region and must be dropped.
        vf = vcf_frame([(1, 'C', 'T', '0/1:15,15:30'),
                        (15990431, 'C', 'T', '0/1:15,15:30')])
        archive = utils.import_variants('CYP4F2', vf)
        self.assertEqual(archive.data.df.POS.to_list(), [15990431])

    def test_chr_prefix_is_removed(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0/1:15,15:30')], chrom='chr19')
        archive = utils.import_variants('CYP4F2', vf)
        self.assertEqual(set(archive.data.df.CHROM), {'19'})

    def test_samples_can_be_subset(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0/1:15,15:30', '0/0:30,0:30')],
                       samples=('A', 'B'))
        self.assertEqual(
            utils.import_variants('CYP4F2', vf, samples=['A']).data.samples,
            ['A'])
        self.assertEqual(
            utils.import_variants('CYP4F2', vf, samples=['A'],
                                  exclude=True).data.samples,
            ['B'])

    def test_duplicate_variants_warn_and_are_dropped(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0/1:15,15:30'),
                        (15990431, 'C', 'T', '1/1:0,30:30')])
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            archive = utils.import_variants('CYP4F2', vf)
        self.assertEqual(len(archive.data.df), 1)
        self.assertEqual(len(caught), 1)
        self.assertIn('duplicate variants', str(caught[0].message))

    def test_long_read_platform_applies_phase_extension(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0|1:15,15:30'),
                        (16008388, 'A', 'C', '0/1:15,15:30')])
        archive = utils.import_variants('CYP4F2', vf, platform='LongRead')
        self.assertEqual(archive.type, 'VcfFrame[Consolidated]')
        self.assertTrue(archive.data.phased)
        # The unphased record gains the PE field holding the anchor scores.
        formats = archive.data.df.FORMAT.to_list()
        self.assertTrue(any(x.endswith(':PE') for x in formats))

    def test_g6pd_is_diploidized(self):
        chrom, start, _ = common.parse_region(pypgx.get_region('G6PD'))
        vf = vcf_frame([(start + 10, 'C', 'T', '1:30:30')],
                       fmt='GT:AD:DP', chrom=chrom)
        archive = utils.import_variants('G6PD', vf)
        self.assertTrue(
            all('/' in x.split(':')[0] or '|' in x.split(':')[0]
                for x in archive.data.df.A))

    def test_reads_a_vcf_file(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0|1:15,15:30')])
        with tempfile.TemporaryDirectory() as t:
            path = bgzipped_vcf(vf, t)
            archive = utils.import_variants('CYP4F2', path)
        self.assertEqual(archive.data.df.POS.to_list(), [15990431])


class TestPredictAlleles(unittest.TestCase):

    def test_packaged_test_data(self):
        cases = {
            'test-data/CYP4F2-GRCh37.zip': '19-16008388-A-C',
            'test-data/CYP4F2-GRCh38.zip': '19-15897578-A-C',
        }
        for path, variant in cases.items():
            with self.subTest(path=path):
                archive = pypgx.predict_alleles(path)
                self.assertEqual(archive.type, 'SampleTable[Alleles]')
                self.assertEqual(
                    archive.data.columns.to_list(),
                    ['Haplotype1', 'Haplotype2', 'AlternativePhase',
                     'VariantData'])
                self.assertEqual(
                    archive.data.loc['A'].to_list(),
                    ['*1;', '*2;', ';', f'*2:{variant}:0.5;*1:default;'])

    def test_compound_heterozygote(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0|1:15,15:30'),
                        (16008388, 'A', 'C', '1|0:15,15:30')])
        archive = pypgx.predict_alleles(utils.import_variants('CYP4F2', vf))
        row = archive.data.loc['A']
        self.assertEqual(row.Haplotype1, '*2;')
        self.assertEqual(row.Haplotype2, '*3;')
        # Both variants on one haplotype would define *4, which is reported as
        # the alternative phase.
        self.assertEqual(row.AlternativePhase, '*4;')

    def test_homozygous_reference(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0|0:30,0:30')])
        archive = pypgx.predict_alleles(utils.import_variants('CYP4F2', vf))
        row = archive.data.loc['A']
        self.assertEqual(row.Haplotype1, '*1;')
        self.assertEqual(row.Haplotype2, '*1;')

    def test_missing_genotype_yields_no_candidates(self):
        vf = vcf_frame([(15990431, 'C', 'T', '.|.:0,0:0')])
        archive = pypgx.predict_alleles(utils.import_variants('CYP4F2', vf))
        row = archive.data.loc['A']
        self.assertEqual(row.Haplotype1, '*1;')

    def test_variants_outside_the_definition_are_ignored(self):
        # 19-15989040-G-C is in the CYP4F2 region but defines no star allele.
        vf = vcf_frame([(15989040, 'G', 'C', '1|1:0,30:30'),
                        (16008388, 'A', 'C', '0|1:15,15:30')])
        archive = pypgx.predict_alleles(utils.import_variants('CYP4F2', vf))
        self.assertEqual(archive.data.loc['A'].Haplotype2, '*2;')

    def test_non_defining_allele_at_a_defining_position(self):
        # 19-16008388-A-C defines CYP4F2*2. The same position with a
        # different ALT defines nothing and must be discarded.
        vf = vcf_frame([(16008388, 'A', 'G', '0|1:15,15:30')])
        archive = pypgx.predict_alleles(utils.import_variants('CYP4F2', vf))
        row = archive.data.loc['A']
        self.assertEqual(row.Haplotype1, '*1;')
        self.assertEqual(row.Haplotype2, '*1;')
        self.assertEqual(row.VariantData, '*1:default;')

    def test_empty_vcf(self):
        vf = vcf_frame([(15989040, 'G', 'C', '0|0:30,0:30')])
        archive = pypgx.predict_alleles(utils.import_variants('CYP4F2', vf))
        self.assertEqual(archive.data.loc['A'].Haplotype1, '*1;')

    def test_variant_synonyms_are_resolved(self):
        # UGT1A1 is the one gene that carries synonymous variant spellings.
        synonyms = pypgx.get_variant_synonyms('UGT1A1')
        self.assertTrue(synonyms)
        chrom, pos, ref, alt = common.parse_variant(list(synonyms)[0])
        vf = vcf_frame([(pos, ref, alt, '0|1:15,15:30')], chrom=chrom)
        archive = pypgx.predict_alleles(
            utils.import_variants('UGT1A1', vf))
        row = archive.data.loc['A']
        self.assertNotEqual(row.Haplotype2, ';')

    def test_rejects_wrong_semantic_type(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0/1:15,15:30')])
        imported = utils.import_variants('CYP4F2', vf)
        self.assertEqual(imported.type, 'VcfFrame[Imported]')
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            pypgx.predict_alleles(imported)


class TestCreateConsolidatedVcf(unittest.TestCase):

    def setUp(self):
        self.imported = utils.import_variants('CYP4F2', vcf_frame([
            (15990431, 'C', 'T', '0/1:15,15:30'),
            (16008388, 'A', 'C', '0/1:15,15:30'),
        ]))
        self.phased_frame = vcf_frame([(15990431, 'C', 'T', '0|1')],
                                      fmt='GT')
        self.phased = sdk.Archive(
            {'Platform': 'WGS', 'Gene': 'CYP4F2', 'Assembly': 'GRCh37',
             'SemanticType': 'VcfFrame[Phased]'},
            self.phased_frame)

    def test_consolidation(self):
        archive = utils.create_consolidated_vcf(self.imported, self.phased)
        self.assertEqual(archive.type, 'VcfFrame[Consolidated]')
        df = archive.data.df
        self.assertEqual(df.POS.to_list(), [15990431, 16008388])
        # The statistically phased record keeps its accompanying data and is
        # flagged in INFO.
        self.assertEqual(df.INFO.iloc[0], 'Phased')
        self.assertEqual(df.FORMAT.iloc[0], 'GT:AD:DP:AF')
        # The leftover unphased record is resolved by phase extension.
        self.assertTrue(df.FORMAT.iloc[1].endswith(':PE'))
        self.assertTrue(archive.data.phased)

    def test_result_is_usable_by_predict_alleles(self):
        archive = utils.create_consolidated_vcf(self.imported, self.phased)
        alleles = pypgx.predict_alleles(archive)
        self.assertEqual(alleles.type, 'SampleTable[Alleles]')
        self.assertEqual(sorted(alleles.data.loc['A'].Haplotype1.split(';')),
                         sorted('*1;'.split(';')))

    def test_chip_platform_keeps_only_the_genotype_field(self):
        metadata = {'Platform': 'Chip', 'Gene': 'CYP4F2',
                    'Assembly': 'GRCh37',
                    'SemanticType': 'VcfFrame[Phased]'}
        imported = sdk.Archive(
            dict(self.imported.metadata, Platform='Chip',
                 SemanticType='VcfFrame[Imported]'),
            self.imported.data)
        archive = utils.create_consolidated_vcf(
            imported, sdk.Archive(metadata, self.phased_frame))
        self.assertEqual(archive.data.df.FORMAT.iloc[0], 'GT')

    def test_phased_variant_absent_from_the_imported_vcf(self):
        # A variant that statistical phasing introduced, for example by
        # imputation, has no accompanying data to copy over.
        phased = sdk.Archive(
            dict(self.phased.metadata),
            vcf_frame([(15989040, 'G', 'C', '0|1')], fmt='GT'))
        archive = utils.create_consolidated_vcf(self.imported, phased)
        row = archive.data.df[archive.data.df.POS == 15989040].iloc[0]
        self.assertEqual(row.A, '0|1')

    def test_rejects_mismatched_metadata(self):
        cases = [('Gene', 'CYP2D6', 'two different genes'),
                 ('Assembly', 'GRCh38', 'two different assemblies'),
                 ('Platform', 'Chip', 'two different platforms')]
        for key, value, message in cases:
            with self.subTest(key=key):
                metadata = dict(self.phased.metadata)
                metadata[key] = value
                other = sdk.Archive(metadata, self.phased_frame)
                with self.assertRaisesRegex(ValueError, message):
                    utils.create_consolidated_vcf(self.imported, other)

    def test_rejects_wrong_semantic_types(self):
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.create_consolidated_vcf(self.phased, self.phased)
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.create_consolidated_vcf(self.imported, self.imported)


class TestPhaseExtension(unittest.TestCase):

    def test_homozygous_calls_are_pseudophased(self):
        vf = vcf_frame([(15990431, 'C', 'T', '1/1:0,30:30')])
        result = utils._phase_extension(vf, 'CYP4F2', 'GRCh37')
        self.assertEqual(result.df.A.iloc[0].split(':')[0], '1|1')
        self.assertTrue(result.df.FORMAT.iloc[0].endswith(':PE'))

    def test_already_phased_rows_are_untouched(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0|1:15,15:30')])
        result = utils._phase_extension(vf, 'CYP4F2', 'GRCh37')
        self.assertEqual(result.df.FORMAT.iloc[0], 'GT:AD:DP')
        self.assertEqual(result.df.A.iloc[0], '0|1:15,15:30')

    def test_anchor_on_the_first_haplotype_flips_the_phase(self):
        # Mirror of the test below: with the anchor on haplotype 1 the
        # unphased genotype is flipped rather than left alone.
        vf = vcf_frame([(16008388, 'A', 'C', '1|0:15,15:30'),
                        (15990431, 'C', 'T', '0/1:15,15:30')])
        result = utils._phase_extension(vf, 'CYP4F2', 'GRCh37')
        unphased = result.df[result.df.POS == 15990431].A.iloc[0]
        self.assertEqual(unphased.split(':')[0], '1|0')
        self.assertEqual(unphased.split(':')[-1], '0,0,1,0')

    def test_variant_synonyms_are_resolved(self):
        # UGT1A1 spells one of its indels two ways. The phase-extension
        # algorithm must look the alias up before searching for star alleles.
        synonyms = pypgx.get_variant_synonyms('UGT1A1')
        alias = '2-234668879-CAT-CATAT'
        self.assertIn(alias, synonyms)
        chrom, pos, ref, alt = common.parse_variant(alias)
        vf = vcf_frame([(pos, ref, alt, '0/1:15,15:30')], chrom=chrom)
        result = utils._phase_extension(vf, 'UGT1A1', 'GRCh37')
        self.assertEqual(result.df.A.iloc[0].split(':')[0], '0|1')
        self.assertTrue(result.df.FORMAT.iloc[0].endswith(':PE'))

    def test_anchor_variant_drives_the_phase(self):
        # 19-16008388-A-C and 19-15990431-C-T together define CYP4F2*4, so an
        # anchored *4 haplotype should pull the unphased variant onto it.
        vf = vcf_frame([(16008388, 'A', 'C', '0|1:15,15:30'),
                        (15990431, 'C', 'T', '0/1:15,15:30')])
        result = utils._phase_extension(vf, 'CYP4F2', 'GRCh37')
        unphased = result.df[result.df.POS == 15990431].A.iloc[0]
        self.assertEqual(unphased.split(':')[0], '0|1')
        # The trailing PE field records four anchor scores.
        self.assertEqual(len(unphased.split(':')[-1].split(',')), 4)


class TestCallPhenotypes(unittest.TestCase):

    def test_calls(self):
        genotypes = genotypes_archive('CYP2D6',
                                      {'A': '*1/*1', 'B': '*4/*5',
                                       'C': 'Indeterminate'})
        archive = utils.call_phenotypes(genotypes)
        self.assertEqual(archive.type, 'SampleTable[Phenotypes]')
        self.assertEqual(archive.data.columns.to_list(), ['Phenotype'])
        self.assertEqual(archive.data.Phenotype.to_dict(),
                         {'A': 'Normal Metabolizer',
                          'B': 'Poor Metabolizer',
                          'C': 'Indeterminate'})

    def test_metadata_keeps_the_gene(self):
        genotypes = genotypes_archive('CYP2D6', {'A': '*1/*1'})
        archive = utils.call_phenotypes(genotypes)
        self.assertEqual(archive.metadata['Gene'], 'CYP2D6')
        self.assertEqual(archive.metadata['SemanticType'],
                         'SampleTable[Phenotypes]')

    def test_rejects_wrong_semantic_type(self):
        alleles = alleles_archive('CYP2D6',
                                  {'A': ['*1;', '*1;', ';', '*1:default;']})
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.call_phenotypes(alleles)

    def test_reads_an_archive_file(self):
        with tempfile.TemporaryDirectory() as t:
            genotypes = genotypes_archive('CYP2D6', {'A': '*4/*5'})
            with quiet():
                genotypes.to_file(f'{t}/g.zip')
            archive = utils.call_phenotypes(f'{t}/g.zip')
        self.assertEqual(archive.data.Phenotype['A'], 'Poor Metabolizer')


class TestCombineResults(unittest.TestCase):

    def setUp(self):
        self.genotypes = genotypes_archive('CYP4F2', {'A': '*1/*2'})
        self.phenotypes = sdk.Archive(
            {'Gene': 'CYP4F2', 'SemanticType': 'SampleTable[Phenotypes]'},
            pd.DataFrame({'Phenotype': ['Indeterminate']}, index=['A']))
        self.alleles = alleles_archive(
            'CYP4F2', {'A': ['*1;', '*2;', ';',
                             '*2:19-16008388-A-C:0.5;*1:default;']})
        self.cnv_calls = cnv_archive('CYP4F2', {'A': 'Normal'})

    def test_all_inputs(self):
        archive = utils.combine_results(
            genotypes=self.genotypes, phenotypes=self.phenotypes,
            alleles=self.alleles, cnv_calls=self.cnv_calls)
        self.assertEqual(archive.type, 'SampleTable[Results]')
        self.assertEqual(
            archive.data.columns.to_list(),
            ['Genotype', 'Phenotype', 'Haplotype1', 'Haplotype2',
             'AlternativePhase', 'VariantData', 'CNV'])
        self.assertEqual(archive.data.loc['A'].Genotype, '*1/*2')
        self.assertEqual(archive.data.loc['A'].CNV, 'Normal')

    def test_missing_inputs_become_nan_columns(self):
        archive = utils.combine_results(genotypes=self.genotypes)
        self.assertEqual(
            archive.data.columns.to_list(),
            ['Genotype', 'Phenotype', 'Haplotype1', 'Haplotype2',
             'AlternativePhase', 'VariantData', 'CNV'])
        self.assertTrue(archive.data.Phenotype.isna().all())
        self.assertTrue(archive.data.CNV.isna().all())

    def test_requires_at_least_one_input(self):
        with self.assertRaisesRegex(ValueError, 'No input data'):
            utils.combine_results()

    def test_rejects_incompatible_genes(self):
        other = sdk.Archive(
            {'Gene': 'CYP2D6', 'SemanticType': 'SampleTable[Phenotypes]'},
            pd.DataFrame({'Phenotype': ['Normal Metabolizer']}, index=['A']))
        with self.assertRaisesRegex(ValueError, 'incompatible inputs'):
            utils.combine_results(genotypes=self.genotypes, phenotypes=other)

    def test_rejects_wrong_semantic_types(self):
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.combine_results(genotypes=self.alleles)
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.combine_results(phenotypes=self.genotypes)
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.combine_results(alleles=self.genotypes)
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.combine_results(cnv_calls=self.genotypes)


class TestCountAlleles(unittest.TestCase):

    def test_counts(self):
        results = results_archive('CYP2D6', {
            'Genotype': ['*1/*1', '*1/*4', '*4/*5', 'Indeterminate'],
        })
        results.data.index = ['A', 'B', 'C', 'D']
        counts = utils.count_alleles(results)
        self.assertEqual(counts['*1'], 3)
        self.assertEqual(counts['*4'], 2)
        self.assertEqual(counts['*5'], 1)
        self.assertEqual(counts['Indeterminate'], 2)
        self.assertEqual(counts.sum(), 8)

    def test_result_is_sorted_by_allele_name(self):
        results = results_archive('CYP2D6', {
            'Genotype': ['*10/*4', '*1/*2'],
        })
        results.data.index = ['A', 'B']
        counts = utils.count_alleles(results)
        self.assertEqual(counts.index.to_list(), ['*1', '*2', '*4', '*10'])

    def test_rejects_wrong_semantic_type(self):
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.count_alleles(genotypes_archive('CYP2D6', {'A': '*1/*1'}))


class TestCompareGenotypes(unittest.TestCase):

    def _results(self, genotypes, cnvs):
        archive = results_archive('CYP4F2',
                                  {'Genotype': genotypes, 'CNV': cnvs})
        archive.data.index = ['A', 'B']
        return archive

    def test_identical_results(self):
        first = self._results(['*1/*1', '*2/*3'], ['Normal', 'Normal'])
        second = self._results(['*1/*1', '*2/*3'], ['Normal', 'Normal'])
        with quiet() as buffer:
            utils.compare_genotypes(first, second)
        output = buffer.getvalue()
        self.assertIn('# Genotype', output)
        self.assertIn('# CNV', output)
        self.assertIn('Concordance: 1.000 (2/2)', output)

    def test_discordant_results(self):
        first = self._results(['*1/*1', '*2/*3'], ['Normal', 'Normal'])
        second = self._results(['*1/*1', '*1/*3'], ['Normal', 'WholeDel1'])
        with quiet() as buffer:
            utils.compare_genotypes(first, second, verbose=True)
        output = buffer.getvalue()
        self.assertIn('Concordance: 0.500 (1/2)', output)
        self.assertIn('Discordant:', output)
        self.assertIn('*2/*3', output)
        self.assertIn('WholeDel1', output)

    def test_missing_calls_are_not_compared(self):
        first = self._results(['*1/*1', '*2/*3'], [np.nan, np.nan])
        second = self._results(['*1/*1', '*2/*3'], [np.nan, np.nan])
        with quiet() as buffer:
            utils.compare_genotypes(first, second)
        output = buffer.getvalue()
        self.assertIn('Total: 2', output)
        self.assertIn('Compared: 0', output)
        self.assertIn('Concordance: N/A', output)

    def test_rejects_wrong_semantic_type(self):
        first = self._results(['*1/*1', '*2/*3'], ['Normal', 'Normal'])
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.compare_genotypes(
                first, genotypes_archive('CYP4F2', {'A': '*1/*1'}))


class TestFilterSamples(unittest.TestCase):

    def test_sample_table(self):
        archive = genotypes_archive('CYP4F2', {'A': '*1/*1', 'B': '*2/*3'})
        self.assertEqual(
            utils.filter_samples(archive, ['B']).data.index.to_list(), ['B'])
        self.assertEqual(
            utils.filter_samples(archive, ['B'],
                                 exclude=True).data.index.to_list(), ['A'])

    def test_vcf_frame(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0/1:15,15:30', '0/0:30,0:30')],
                       samples=('A', 'B'))
        archive = utils.import_variants('CYP4F2', vf)
        self.assertEqual(utils.filter_samples(archive, ['A']).data.samples,
                         ['A'])
        self.assertEqual(
            utils.filter_samples(archive, ['A'], exclude=True).data.samples,
            ['B'])

    def test_cov_frame(self):
        frame = pd.DataFrame({'Chromosome': ['1'], 'Position': [100],
                              'A': [1.0], 'B': [2.0]})
        archive = sdk.Archive(
            {'Gene': 'GSTM1', 'Assembly': 'GRCh37', 'Platform': 'WGS',
             'SemanticType': 'CovFrame[ReadDepth]'},
            pycov.CovFrame(frame))
        self.assertEqual(utils.filter_samples(archive, ['B']).data.samples,
                         ['B'])

    def test_metadata_is_copied(self):
        archive = genotypes_archive('CYP4F2', {'A': '*1/*1'})
        filtered = utils.filter_samples(archive, ['A'])
        self.assertEqual(filtered.metadata, archive.metadata)
        self.assertIsNot(filtered.metadata, archive.metadata)

    def test_accepts_a_sample_file(self):
        archive = genotypes_archive('CYP4F2', {'A': '*1/*1', 'B': '*2/*3'})
        with tempfile.TemporaryDirectory() as t:
            path = f'{t}/samples.list'
            with open(path, 'w') as f:
                f.write('B\n')
            self.assertEqual(
                utils.filter_samples(archive, path).data.index.to_list(),
                ['B'])


class TestPrint(unittest.TestCase):

    def test_print_metadata(self):
        with quiet() as buffer:
            utils.print_metadata('test-data/CYP4F2-GRCh37.zip')
        output = buffer.getvalue()
        self.assertIn('Gene=CYP4F2', output)
        self.assertIn('Assembly=GRCh37', output)
        self.assertIn('SemanticType=VcfFrame[Consolidated]', output)

    def test_print_data_sample_table(self):
        with tempfile.TemporaryDirectory() as t:
            archive = genotypes_archive('CYP4F2',
                                        {'A': '*1/*1', 'B': '*2/*3'})
            with quiet():
                archive.to_file(f'{t}/g.zip')
            with quiet() as buffer:
                utils.print_data(f'{t}/g.zip')
        output = buffer.getvalue()
        self.assertIn('Genotype', output)
        self.assertIn('*2/*3', output)

    def test_print_data_vcf_frame(self):
        with quiet() as buffer:
            utils.print_data('test-data/CYP4F2-GRCh37.zip')
        self.assertIn('CHROM', buffer.getvalue())

    def test_print_data_cov_frame(self):
        with tempfile.TemporaryDirectory() as t:
            frame = pd.DataFrame({'Chromosome': ['1'], 'Position': [100],
                                  'A': [1.0]})
            archive = sdk.Archive(
                {'Gene': 'GSTM1', 'Assembly': 'GRCh37', 'Platform': 'WGS',
                 'SemanticType': 'CovFrame[ReadDepth]'},
                pycov.CovFrame(frame))
            with quiet():
                archive.to_file(f'{t}/c.zip')
            with quiet() as buffer:
                utils.print_data(f'{t}/c.zip')
        self.assertIn('Position', buffer.getvalue())


class TestCreateRegionsBed(unittest.TestCase):

    def test_default(self):
        bf = pypgx.create_regions_bed()
        df = bf.gr.df
        self.assertEqual(df.columns.to_list(),
                         ['Chromosome', 'Start', 'End', 'Name'])
        self.assertEqual(len(df), len(pypgx.list_genes(mode='all')))
        self.assertFalse(any(str(x).startswith('chr') for x in df.Chromosome))

    def test_add_chr_prefix(self):
        bf = pypgx.create_regions_bed(add_chr_prefix=True)
        self.assertTrue(
            all(str(x).startswith('chr') for x in bf.gr.df.Chromosome))

    def test_merge_drops_names(self):
        bf = pypgx.create_regions_bed(merge=True)
        self.assertNotIn('Name', bf.gr.df.columns)

    def test_gene_subsets(self):
        every = len(pypgx.create_regions_bed().gr.df)
        target = len(pypgx.create_regions_bed(target_genes=True).gr.df)
        sv = len(pypgx.create_regions_bed(sv_genes=True).gr.df)
        var = len(pypgx.create_regions_bed(var_genes=True).gr.df)
        self.assertEqual(target, len(pypgx.list_genes(mode='target')))
        self.assertLess(target, every)
        self.assertLess(sv, target)
        self.assertLess(var, target)
        self.assertEqual(sv, len(SV_GENE_SAMPLES))

    def test_explicit_gene_list(self):
        bf = pypgx.create_regions_bed(genes=['CYP2D6', 'CYP4F2'])
        self.assertEqual(sorted(bf.gr.df.Name), ['CYP2D6', 'CYP4F2'])

    def test_exclude(self):
        bf = pypgx.create_regions_bed(genes=['CYP2D6'], exclude=True)
        self.assertNotIn('CYP2D6', bf.gr.df.Name.to_list())
        self.assertEqual(len(bf.gr.df),
                         len(pypgx.list_genes(mode='all')) - 1)

    def test_assembly_changes_coordinates(self):
        a = pypgx.create_regions_bed(genes=['CYP2D6']).gr.df
        b = pypgx.create_regions_bed(genes=['CYP2D6'],
                                     assembly='GRCh38').gr.df
        self.assertNotEqual(a.Start.iloc[0], b.Start.iloc[0])

    def test_regions_match_the_gene_table(self):
        bf = pypgx.create_regions_bed(genes=['CYP2D6'])
        _, start, end = common.parse_region(pypgx.get_region('CYP2D6'))
        row = bf.gr.df.iloc[0]
        self.assertEqual(int(row.Start), start)
        self.assertEqual(int(row.End), end)


class TestCreateInputVcf(unittest.TestCase):

    def test_rejects_a_bad_suffix(self):
        with self.assertRaisesRegex(ValueError, r'\.vcf\.gz'):
            utils.create_input_vcf('out.vcf', 'ref.fa', ['a.bam'])


class TestCopyNumber(unittest.TestCase):
    """Read depth, copy number, and the SVM-based CNV caller."""

    @classmethod
    def setUpClass(cls):
        cls.depth_of_coverage, cls.control_statistics, cls.labels = \
            copy_number_fixture()
        cls.read_depth = utils.import_read_depth(CN_GENE,
                                                 cls.depth_of_coverage)
        cls.copy_number = utils.compute_copy_number(cls.read_depth,
                                                    cls.control_statistics)
        with quiet():
            cls.model = utils.train_cnv_caller(cls.copy_number,
                                               cls.fresh_calls())

    @classmethod
    def fresh_calls(cls):
        # train_cnv_caller and test_cnv_caller add a 'Code' column to the
        # SampleTable[CNVCalls] they are given, so every call gets its own.
        return cnv_archive(CN_GENE, dict(cls.labels))

    def test_import_read_depth(self):
        self.assertEqual(self.read_depth.type, 'CovFrame[ReadDepth]')
        self.assertEqual(self.read_depth.metadata['Gene'], CN_GENE)
        self.assertEqual(self.read_depth.metadata['Platform'], 'WGS')
        self.assertEqual(self.read_depth.data.samples,
                         list(self.labels))
        _, start, end = common.parse_region(pypgx.get_region(CN_GENE))
        self.assertGreaterEqual(self.read_depth.data.df.Position.min(), start)
        self.assertLessEqual(self.read_depth.data.df.Position.max(), end)

    def test_import_read_depth_subsets_samples(self):
        archive = utils.import_read_depth(CN_GENE, self.depth_of_coverage,
                                          samples=['N0', 'N1'])
        self.assertEqual(archive.data.samples, ['N0', 'N1'])
        archive = utils.import_read_depth(CN_GENE, self.depth_of_coverage,
                                          samples=['N0'], exclude=True)
        self.assertNotIn('N0', archive.data.samples)

    def test_import_read_depth_rejects_wrong_semantic_type(self):
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.import_read_depth(CN_GENE, self.read_depth)

    def test_compute_copy_number(self):
        self.assertEqual(self.copy_number.type, 'CovFrame[CopyNumber]')
        self.assertEqual(self.copy_number.metadata['Control'], 'VDR')
        self.assertEqual(self.copy_number.metadata['Samples'], 'None')
        # Depth 60 against a control median of 60 is two copies.
        self.assertAlmostEqual(self.copy_number.data.df.N0.iloc[0], 2.0,
                               places=1)
        # The deleted block halves to one copy.
        deleted = self.copy_number.data.df.D0
        self.assertAlmostEqual(deleted.iloc[len(deleted) // 2], 1.0, places=1)

    def test_compute_copy_number_rejects_different_sample_sets(self):
        statistics = self.control_statistics.data.iloc[:2]
        other = sdk.Archive(self.control_statistics.copy_metadata(),
                            statistics)
        with self.assertRaisesRegex(ValueError, 'Different sample sets'):
            utils.compute_copy_number(self.read_depth, other)

    def test_compute_copy_number_inter_sample_normalization(self):
        # For targeted sequencing the method also normalizes across samples.
        read_depth = sdk.Archive(self.read_depth.copy_metadata(),
                                 self.read_depth.data)
        read_depth.metadata['Platform'] = 'Targeted'
        statistics = sdk.Archive(self.control_statistics.copy_metadata(),
                                 self.control_statistics.data)
        statistics.metadata['Platform'] = 'Targeted'
        default = utils.compute_copy_number(read_depth, statistics)
        self.assertEqual(default.metadata['Samples'], 'None')
        named = utils.compute_copy_number(read_depth, statistics,
                                          samples_without_sv=['N0', 'N1'])
        self.assertEqual(named.metadata['Samples'], 'N0,N1')
        self.assertAlmostEqual(named.data.df.N0.iloc[0], 2.0, places=1)

    def test_process_copy_number_fills_the_whole_region(self):
        processed = utils._process_copy_number(self.copy_number)
        observed = self.copy_number.data.df.Position
        # One row per base, from one position before the first observation
        # through the last one.
        self.assertEqual(len(processed.data.df),
                         int(observed.iat[-1]) - int(observed.iat[0]) + 2)
        self.assertFalse(processed.data.df.isnull().values.any())
        # Known quirk: the dense coordinate used to drive the fill is dropped
        # afterwards, so the Position column still holds only the observed
        # positions, forward filled. That is why
        # plot_bam_copy_number(fitted=True) draws the fitted line against
        # repeated x values. Fixing that should make this assertion fail.
        self.assertEqual(processed.data.df.Position.nunique(), len(observed))
        self.assertTrue(processed.data.df.Position.is_monotonic_increasing)
        self.assertEqual(processed.metadata, self.copy_number.metadata)
        # The input must not be modified in place.
        self.assertNotEqual(len(self.copy_number.data.df),
                            len(processed.data.df))

    def test_process_copy_number_rejects_missing_values(self):
        # A sample with no depth at all survives both the forward and the
        # backward fill, so the method must refuse it rather than hand NaNs
        # to the classifier.
        frame = self.copy_number.data.copy_df()
        frame['EMPTY'] = np.nan
        archive = sdk.Archive(self.copy_number.copy_metadata(),
                              pycov.CovFrame(frame))
        with self.assertRaisesRegex(ValueError, 'Missing values'):
            utils._process_copy_number(archive)

    def test_train_cnv_caller(self):
        self.assertEqual(self.model.type, 'Model[CNV]')
        self.assertEqual(self.model.metadata['Gene'], CN_GENE)
        self.assertEqual(self.model.metadata['Assembly'], 'GRCh37')

    def test_train_cnv_caller_reports_accuracy(self):
        with quiet() as buffer:
            utils.train_cnv_caller(self.copy_number, self.fresh_calls())
        self.assertIn('Accuracy:', buffer.getvalue())

    def test_train_cnv_caller_rejects_mismatched_metadata(self):
        calls = self.fresh_calls()
        calls.metadata['Gene'] = 'CYP2D6'
        with self.assertRaises(sdk.utils.IncorrectMetadataError):
            utils.train_cnv_caller(self.copy_number, calls)

    def test_test_cnv_caller_writes_reports(self):
        with tempfile.TemporaryDirectory() as t:
            with quiet() as buffer:
                utils.test_cnv_caller(
                    self.model, self.copy_number, self.fresh_calls(),
                    confusion_matrix=f'{t}/cm.csv',
                    comparison_table=f'{t}/ct.csv')
            self.assertIn('Accuracy:', buffer.getvalue())
            matrix = pd.read_csv(f'{t}/cm.csv', index_col=0)
            table = pd.read_csv(f'{t}/ct.csv')
        names = pypgx.load_cnv_table()
        names = names[names.Gene == CN_GENE].Name.to_list()
        self.assertEqual(matrix.columns.to_list(), names)
        self.assertEqual(matrix.index.to_list(), names)
        self.assertEqual(matrix.loc['Normal', 'Normal'], 6)
        self.assertEqual(matrix.loc['WholeDel1', 'WholeDel1'], 6)
        self.assertEqual(table.columns.to_list(),
                         ['Sample', 'Actual', 'Predicted', 'Identical'])
        self.assertTrue(table.Identical.all())

    def test_test_cnv_caller_rejects_wrong_semantic_types(self):
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.test_cnv_caller(self.copy_number, self.copy_number,
                                  self.fresh_calls())

    def test_predict_cnv(self):
        with temporary_bundle():
            predictions = utils.predict_cnv(self.copy_number,
                                            cnv_caller=self.model)
        self.assertEqual(predictions.type, 'SampleTable[CNVCalls]')
        self.assertEqual(predictions.data.columns.to_list(), ['CNV'])
        self.assertEqual(predictions.data.CNV.to_dict(), self.labels)

    @unittest.expectedFailure
    def test_predict_cnv_should_not_need_the_bundle(self):
        # KNOWN DEFECT. predict_cnv formats the path to the packaged CNV
        # caller before it looks at the cnv_caller argument, so a user who
        # trained their own model still has to have the pypgx-bundle
        # directory on disk. When this starts passing, drop the
        # expectedFailure decorator.
        original = os.environ.get('PYPGX_BUNDLE')
        try:
            os.environ['PYPGX_BUNDLE'] = '/no/such/pypgx-bundle'
            predictions = utils.predict_cnv(self.copy_number,
                                            cnv_caller=self.model)
        finally:
            if original is None:
                os.environ.pop('PYPGX_BUNDLE', None)
            else:
                os.environ['PYPGX_BUNDLE'] = original
        self.assertEqual(predictions.data.CNV.to_dict(), self.labels)

    def test_predict_cnv_rejects_a_non_model(self):
        with temporary_bundle():
            with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
                utils.predict_cnv(self.copy_number,
                                  cnv_caller=self.fresh_calls())

    def test_predict_cnv_rejects_wrong_input_type(self):
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            utils.predict_cnv(self.read_depth, cnv_caller=self.model)

    def test_model_round_trip(self):
        with tempfile.TemporaryDirectory() as t:
            with quiet():
                self.model.to_file(f'{t}/m.zip')
            loaded = sdk.Archive.from_file(f'{t}/m.zip')
            with temporary_bundle():
                predictions = utils.predict_cnv(self.copy_number,
                                                cnv_caller=f'{t}/m.zip')
        self.assertEqual(loaded.type, 'Model[CNV]')
        self.assertEqual(loaded.metadata, self.model.metadata)
        self.assertEqual(predictions.data.CNV.to_dict(), self.labels)

    def test_print_data_rejects_a_model(self):
        with tempfile.TemporaryDirectory() as t:
            with quiet():
                self.model.to_file(f'{t}/m.zip')
            with self.assertRaisesRegex(ValueError, 'cannot be printed'):
                utils.print_data(f'{t}/m.zip')


########
# Plot #
########

class TestPlot(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        depth_of_coverage, control_statistics, _ = copy_number_fixture(
            normal=1, deleted=1)
        cls.read_depth = utils.import_read_depth(CN_GENE, depth_of_coverage)
        cls.copy_number = utils.compute_copy_number(cls.read_depth,
                                                    control_statistics)
        chrom = common.parse_region(pypgx.get_region(CN_GENE))[0]
        pos, ref, alt = CN_VARIANT
        cls.imported_variants = utils.import_variants(
            CN_GENE,
            vcf_frame([(pos, ref, alt, '0/1:15,15:30', '0/1:20,10:30')],
                      samples=('N0', 'D0'), chrom=chrom))

    def test_plot_bam_copy_number(self):
        figs = plot.plot_bam_copy_number(self.copy_number, path='-')
        self.assertEqual(len(figs), 2)

    def test_plot_bam_copy_number_fitted(self):
        figs = plot.plot_bam_copy_number(self.copy_number, path='-',
                                         fitted=True, samples=['N0'])
        self.assertEqual(len(figs), 1)

    def test_plot_bam_copy_number_writes_files(self):
        with tempfile.TemporaryDirectory() as t:
            self.assertIsNone(
                plot.plot_bam_copy_number(self.copy_number, path=t,
                                          samples=['N0']))
            self.assertEqual(os.listdir(t), ['N0.png'])
            self.assertGreater(os.path.getsize(f'{t}/N0.png'), 0)

    def test_plot_bam_read_depth(self):
        figs = plot.plot_bam_read_depth(self.read_depth, path='-',
                                        samples=['N0'])
        self.assertEqual(len(figs), 1)

    def test_plot_vcf_allele_fraction(self):
        figs = plot.plot_vcf_allele_fraction(self.imported_variants, path='-')
        self.assertEqual(len(figs), 2)

    def test_plot_cn_af(self):
        figs = plot.plot_cn_af(self.copy_number, self.imported_variants,
                               path='-', samples=['N0'])
        self.assertEqual(len(figs), 1)

    def test_plot_vcf_read_depth(self):
        chrom = common.parse_region(pypgx.get_region(CN_GENE))[0]
        pos, ref, alt = CN_VARIANT
        vf = vcf_frame([(pos, ref, alt, '0/1:15,15:30')], chrom=chrom)
        with tempfile.TemporaryDirectory() as t:
            figs = plot.plot_vcf_read_depth(CN_GENE, bgzipped_vcf(vf, t),
                                            path='-')
        self.assertEqual(len(figs), 1)

    def test_plot_exons_handles_a_gene_with_a_paralog(self):
        # CYP2D6's paralog CYP2D7 is a pseudogene, so the exon helpers must
        # keep accepting non-target genes.
        fig, ax = matplotlib.pyplot.subplots()
        try:
            plot._plot_exons('CYP2D6', 'GRCh37', ax)
            self.assertEqual(ax.get_ylim(), (-1.5, 1.5))
        finally:
            matplotlib.pyplot.close(fig)

    def test_plot_exons_handles_a_gene_without_a_paralog(self):
        fig, ax = matplotlib.pyplot.subplots()
        try:
            plot._plot_exons('CYP2E1', 'GRCh37', ax)
        finally:
            matplotlib.pyplot.close(fig)

    def test_plot_writes_into_an_explicit_directory(self):
        chrom = common.parse_region(pypgx.get_region(CN_GENE))[0]
        pos, ref, alt = CN_VARIANT
        vf = vcf_frame([(pos, ref, alt, '0/1:15,15:30')], chrom=chrom)
        with tempfile.TemporaryDirectory() as t:
            vcf = bgzipped_vcf(vf, t)
            for name, call in [
                ('read_depth', lambda d: plot.plot_bam_read_depth(
                    self.read_depth, path=d, samples=['N0'])),
                ('cn_af', lambda d: plot.plot_cn_af(
                    self.copy_number, self.imported_variants, path=d,
                    samples=['N0'])),
                ('allele_fraction', lambda d: plot.plot_vcf_allele_fraction(
                    self.imported_variants, path=d, samples=['N0'])),
                ('vcf_read_depth', lambda d: plot.plot_vcf_read_depth(
                    CN_GENE, vcf, path=d)),
            ]:
                with self.subTest(plot=name):
                    directory = f'{t}/{name}'
                    os.mkdir(directory)
                    self.assertIsNone(call(directory))
                    self.assertTrue(os.listdir(directory))

    def test_plot_accepts_archive_files(self):
        with tempfile.TemporaryDirectory() as t:
            with quiet():
                self.copy_number.to_file(f'{t}/cn.zip')
                self.read_depth.to_file(f'{t}/rd.zip')
                self.imported_variants.to_file(f'{t}/iv.zip')
            self.assertEqual(
                len(plot.plot_bam_copy_number(f'{t}/cn.zip', path='-',
                                              samples=['N0'])), 1)
            self.assertEqual(
                len(plot.plot_bam_read_depth(f'{t}/rd.zip', path='-',
                                             samples=['N0'])), 1)
            self.assertEqual(
                len(plot.plot_vcf_allele_fraction(f'{t}/iv.zip', path='-',
                                                  samples=['N0'])), 1)
            self.assertEqual(
                len(plot.plot_cn_af(f'{t}/cn.zip', f'{t}/iv.zip', path='-',
                                    samples=['N0'])), 1)

    def test_plot_defaults_to_every_sample(self):
        self.assertEqual(len(plot.plot_bam_read_depth(self.read_depth,
                                                      path='-')), 2)
        self.assertEqual(len(plot.plot_cn_af(self.copy_number,
                                             self.imported_variants,
                                             path='-')), 2)

    def test_plot_defaults_to_the_working_directory(self):
        chrom = common.parse_region(pypgx.get_region(CN_GENE))[0]
        pos, ref, alt = CN_VARIANT
        vf = vcf_frame([(pos, ref, alt, '0/1:15,15:30')], chrom=chrom)
        with in_temp_dir() as t:
            path = bgzipped_vcf(vf, t)
            plot.plot_bam_copy_number(self.copy_number, samples=['N0'])
            plot.plot_bam_read_depth(self.read_depth, samples=['N0'])
            plot.plot_vcf_allele_fraction(self.imported_variants,
                                          samples=['N0'])
            plot.plot_cn_af(self.copy_number, self.imported_variants,
                            samples=['N0'])
            plot.plot_vcf_read_depth(CN_GENE, path)
            self.assertIn('N0.png', os.listdir(t))
            self.assertIn('A.png', os.listdir(t))

    def test_plot_accepts_a_sample_file(self):
        with tempfile.TemporaryDirectory() as t:
            listing = f'{t}/samples.list'
            with open(listing, 'w') as f:
                f.write('N0\n')
            self.assertEqual(
                len(plot.plot_bam_copy_number(self.copy_number, path='-',
                                              samples=listing)), 1)
            self.assertEqual(
                len(plot.plot_vcf_allele_fraction(self.imported_variants,
                                                  path='-',
                                                  samples=listing)), 1)
            chrom = common.parse_region(pypgx.get_region(CN_GENE))[0]
            pos, ref, alt = CN_VARIANT
            vf = vcf_frame([(pos, ref, alt, '0/1:15,15:30')], samples=('N0',),
                           chrom=chrom)
            self.assertEqual(
                len(plot.plot_vcf_read_depth(CN_GENE, bgzipped_vcf(vf, t),
                                             path='-', samples=listing)), 1)

    def test_plot_rejects_wrong_semantic_types(self):
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            plot.plot_bam_copy_number(self.read_depth, path='-')
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            plot.plot_bam_read_depth(self.copy_number, path='-')
        with self.assertRaises(sdk.utils.IncorrectSemanticTypeError):
            plot.plot_vcf_allele_fraction(self.copy_number, path='-')


############
# Pipeline #
############

class TestPipeline(unittest.TestCase):
    """
    End-to-end runs that never need Beagle.

    A fully phased input VCF makes the pipelines skip statistical phasing,
    which is the only step that shells out to an external program.
    """

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def _cyp4f2_vcf(self):
        vf = vcf_frame([(15990431, 'C', 'T', '0|1:15,15:30'),
                        (16008388, 'A', 'C', '1|0:15,15:30')])
        return bgzipped_vcf(vf, self.tmp.name)

    def test_run_chip_pipeline(self):
        output = f'{self.tmp.name}/chip'
        with quiet(), no_warnings():
            pypgx.run_chip_pipeline('CYP4F2', output, self._cyp4f2_vcf())
        self.assertEqual(
            sorted(os.listdir(output)),
            ['alleles.zip', 'genotypes.zip', 'imported-variants.zip',
             'phenotypes.zip', 'results.zip'])
        results = sdk.Archive.from_file(f'{output}/results.zip')
        self.assertEqual(results.type, 'SampleTable[Results]')
        self.assertEqual(results.data.loc['A'].Genotype, '*2/*3')

    def test_run_chip_pipeline_force(self):
        output = f'{self.tmp.name}/chip-force'
        vcf = self._cyp4f2_vcf()
        with quiet(), no_warnings():
            pypgx.run_chip_pipeline('CYP4F2', output, vcf)
            with self.assertRaises(FileExistsError):
                pypgx.run_chip_pipeline('CYP4F2', output, vcf)
            pypgx.run_chip_pipeline('CYP4F2', output, vcf, force=True)
        self.assertTrue(os.path.exists(f'{output}/results.zip'))

    def test_run_chip_pipeline_rejects_non_target_gene(self):
        with self.assertRaises(sdk.utils.NotTargetGeneError):
            pypgx.run_chip_pipeline('CYP2D7', f'{self.tmp.name}/nope',
                                    self._cyp4f2_vcf())

    def test_run_long_read_pipeline(self):
        output = f'{self.tmp.name}/longread'
        with quiet(), no_warnings():
            pypgx.run_long_read_pipeline('CYP4F2', output, self._cyp4f2_vcf())
        self.assertEqual(
            sorted(os.listdir(output)),
            ['alleles.zip', 'consolidated-variants.zip', 'genotypes.zip',
             'phenotypes.zip', 'results.zip'])
        consolidated = sdk.Archive.from_file(
            f'{output}/consolidated-variants.zip')
        self.assertEqual(consolidated.type, 'VcfFrame[Consolidated]')
        self.assertEqual(consolidated.metadata['Platform'], 'LongRead')

    def test_run_long_read_pipeline_rejects_non_target_gene(self):
        with self.assertRaises(sdk.utils.NotTargetGeneError):
            pypgx.run_long_read_pipeline('EGFR', f'{self.tmp.name}/nope',
                                         self._cyp4f2_vcf())

    def test_run_ngs_pipeline_variants_only(self):
        output = f'{self.tmp.name}/ngs-variants'
        with quiet(), no_warnings():
            pypgx.run_ngs_pipeline('CYP4F2', output,
                                   variants=self._cyp4f2_vcf(),
                                   do_not_plot_allele_fraction=True)
        self.assertIn('alleles.zip', os.listdir(output))
        self.assertNotIn('copy-number.zip', os.listdir(output))
        results = sdk.Archive.from_file(f'{output}/results.zip')
        self.assertEqual(results.data.loc['A'].Genotype, '*2/*3')

    def test_run_ngs_pipeline_plots_allele_fraction(self):
        output = f'{self.tmp.name}/ngs-plots'
        with quiet(), no_warnings():
            pypgx.run_ngs_pipeline('CYP4F2', output,
                                   variants=self._cyp4f2_vcf())
        self.assertEqual(os.listdir(f'{output}/allele-fraction-profile'),
                         ['A.png'])

    def test_run_ngs_pipeline_requires_control_statistics_for_sv(self):
        depth_of_coverage, _, _ = copy_number_fixture(normal=1, deleted=1)
        with self.assertRaisesRegex(ValueError, 'SampleTable\\[Statistics\\]'):
            with quiet(), no_warnings():
                pypgx.run_ngs_pipeline(
                    CN_GENE, f'{self.tmp.name}/ngs-nostats',
                    depth_of_coverage=depth_of_coverage)

    def test_run_ngs_pipeline_warns_about_ignored_inputs(self):
        # CYP3A5 has no star allele defined by SV, so copy number inputs are
        # ignored with a warning.
        depth_of_coverage, control_statistics, _ = copy_number_fixture(
            normal=1, deleted=1)
        variants = bgzipped_vcf(
            vcf_frame([(99250236, 'G', 'T', '0|1:15,15:30')], chrom='7'),
            self.tmp.name, name='cyp3a5.vcf')
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            with quiet():
                pypgx.run_ngs_pipeline(
                    'CYP3A5', f'{self.tmp.name}/ngs-ignored',
                    variants=variants,
                    depth_of_coverage=depth_of_coverage,
                    control_statistics=control_statistics,
                    do_not_plot_allele_fraction=True)
        messages = [str(x.message) for x in caught]
        self.assertTrue(
            any('CovFrame[DepthOfCoverage]' in x for x in messages))
        self.assertTrue(any('SampleTable[Statistics]' in x for x in messages))

    def test_run_ngs_pipeline_full(self):
        output = f'{self.tmp.name}/ngs-full'
        depth_of_coverage, control_statistics, labels = copy_number_fixture()
        read_depth = utils.import_read_depth(CN_GENE, depth_of_coverage)
        copy_number = utils.compute_copy_number(read_depth,
                                                control_statistics)
        with quiet():
            model = utils.train_cnv_caller(copy_number,
                                           cnv_archive(CN_GENE, dict(labels)))

        chrom = common.parse_region(pypgx.get_region(CN_GENE))[0]
        pos, ref, alt = CN_VARIANT
        samples = list(labels)
        row = [pos, ref, alt] + [
            '0|1:15,15:30' if i % 2 else '0|0:30,0:30'
            for i in range(len(samples))
        ]
        vcf = bgzipped_vcf(vcf_frame([tuple(row)], samples=tuple(samples),
                                     chrom=chrom),
                           self.tmp.name, name='full.vcf')

        with quiet(), no_warnings(), temporary_bundle():
            pypgx.run_ngs_pipeline(CN_GENE, output, variants=vcf,
                                   depth_of_coverage=depth_of_coverage,
                                   control_statistics=control_statistics,
                                   cnv_caller=model)

        self.assertEqual(
            sorted(os.listdir(output)),
            ['allele-fraction-profile', 'alleles.zip', 'cnv-calls.zip',
             'copy-number-profile', 'copy-number.zip', 'genotypes.zip',
             'imported-variants.zip', 'phenotypes.zip', 'read-depth.zip',
             'results.zip'])

        cnv_calls = sdk.Archive.from_file(f'{output}/cnv-calls.zip')
        self.assertEqual(cnv_calls.data.CNV.to_dict(), labels)

        results = sdk.Archive.from_file(f'{output}/results.zip')
        self.assertEqual(set(results.data.index), set(samples))
        # An even-indexed sample is homozygous reference and has two copies.
        self.assertEqual(results.data.loc['N0'].Genotype, '*A/*A')
        self.assertEqual(results.data.loc['N0'].CNV, 'Normal')
        # An odd-indexed deleted sample carries *B and a gene deletion.
        self.assertEqual(results.data.loc['D1'].Genotype, '*0/*B')
        self.assertEqual(results.data.loc['D1'].CNV, 'WholeDel1')

        self.assertEqual(len(os.listdir(f'{output}/copy-number-profile')),
                         len(samples))

    def test_run_ngs_pipeline_rejects_non_target_gene(self):
        with self.assertRaises(sdk.utils.NotTargetGeneError):
            pypgx.run_ngs_pipeline('NOTAGENE', f'{self.tmp.name}/nope')

    def test_run_ngs_pipeline_force(self):
        output = f'{self.tmp.name}/ngs-force'
        vcf = self._cyp4f2_vcf()
        with quiet(), no_warnings():
            pypgx.run_ngs_pipeline('CYP4F2', output, variants=vcf,
                                   do_not_plot_allele_fraction=True)
            with self.assertRaises(FileExistsError):
                pypgx.run_ngs_pipeline('CYP4F2', output, variants=vcf,
                                       do_not_plot_allele_fraction=True)
            pypgx.run_ngs_pipeline('CYP4F2', output, variants=vcf,
                                   force=True,
                                   do_not_plot_allele_fraction=True)
        self.assertTrue(os.path.exists(f'{output}/results.zip'))

    def test_run_long_read_pipeline_force(self):
        output = f'{self.tmp.name}/longread-force'
        vcf = self._cyp4f2_vcf()
        with quiet(), no_warnings():
            pypgx.run_long_read_pipeline('CYP4F2', output, vcf)
            pypgx.run_long_read_pipeline('CYP4F2', output, vcf, force=True)
        self.assertTrue(os.path.exists(f'{output}/results.zip'))

    def test_run_ngs_pipeline_mt_rnr1(self):
        # Mitochondrial variants are haploid, so the pipeline pseudophases
        # them instead of running statistical phasing.
        output = f'{self.tmp.name}/mt'
        vcf = bgzipped_vcf(
            vcf_frame([(663, 'A', 'G', '0/1:15,15:30')], chrom='M'),
            self.tmp.name, name='mt.vcf')
        with quiet(), no_warnings():
            pypgx.run_ngs_pipeline('MT-RNR1', output, variants=vcf)
        consolidated = sdk.Archive.from_file(
            f'{output}/consolidated-variants.zip')
        self.assertEqual(consolidated.type, 'VcfFrame[Consolidated]')
        self.assertTrue(consolidated.data.phased)
        results = sdk.Archive.from_file(f'{output}/results.zip')
        self.assertEqual(results.data.loc['A'].Genotype,
                         'Reference/m.663A>G')

    def test_run_ngs_pipeline_warns_when_the_vcf_is_empty(self):
        # Every record falls outside the gene region, so there is nothing to
        # plot an allele fraction profile from.
        output = f'{self.tmp.name}/mt-empty'
        vcf = bgzipped_vcf(
            vcf_frame([(100000, 'A', 'G', '0/1:15,15:30')], chrom='M'),
            self.tmp.name, name='mt-empty.vcf')
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            with quiet():
                pypgx.run_ngs_pipeline('MT-RNR1', output, variants=vcf)
        messages = [str(x.message) for x in caught]
        self.assertTrue(any('input VCF is empty' in x for x in messages))
        self.assertFalse(os.path.exists(f'{output}/allele-fraction-profile'))

    def test_run_ngs_pipeline_accepts_archive_files(self):
        # GSTT1 has no star allele defined by SNVs/indels, so copy number
        # data on its own is a complete input.
        output = f'{self.tmp.name}/ngs-files'
        depth_of_coverage, control_statistics, labels = copy_number_fixture(
            gene='GSTT1')
        read_depth = utils.import_read_depth('GSTT1', depth_of_coverage)
        copy_number = utils.compute_copy_number(read_depth,
                                                control_statistics)
        with quiet():
            model = utils.train_cnv_caller(copy_number,
                                           cnv_archive('GSTT1', dict(labels)))
            depth_of_coverage.to_file(f'{self.tmp.name}/doc.zip')
            control_statistics.to_file(f'{self.tmp.name}/stats.zip')
            model.to_file(f'{self.tmp.name}/model.zip')
        keep = ['N0', 'N1', 'D0', 'D1']
        with quiet(), no_warnings(), temporary_bundle():
            pypgx.run_ngs_pipeline(
                'GSTT1', output,
                depth_of_coverage=f'{self.tmp.name}/doc.zip',
                control_statistics=f'{self.tmp.name}/stats.zip',
                cnv_caller=f'{self.tmp.name}/model.zip',
                samples=keep, do_not_plot_copy_number=True)
        cnv_calls = sdk.Archive.from_file(f'{output}/cnv-calls.zip')
        self.assertEqual(cnv_calls.data.index.to_list(), keep)
        self.assertEqual(cnv_calls.data.CNV.to_dict(),
                         {k: labels[k] for k in keep})

    def test_run_ngs_pipeline_warns_about_ignored_variants(self):
        # GSTT1 has no star allele defined by SNVs/indels, so a VCF is
        # ignored with a warning.
        output = f'{self.tmp.name}/gstt1'
        depth_of_coverage, control_statistics, labels = copy_number_fixture(
            gene='GSTT1')
        read_depth = utils.import_read_depth('GSTT1', depth_of_coverage)
        copy_number = utils.compute_copy_number(read_depth,
                                                control_statistics)
        with quiet():
            model = utils.train_cnv_caller(copy_number,
                                           cnv_archive('GSTT1', dict(labels)))
        vcf = bgzipped_vcf(
            vcf_frame([(24375000, 'C', 'T', '0|1:15,15:30')], chrom='22'),
            self.tmp.name, name='gstt1.vcf')
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            with quiet(), temporary_bundle():
                pypgx.run_ngs_pipeline(
                    'GSTT1', output, variants=vcf,
                    depth_of_coverage=depth_of_coverage,
                    control_statistics=control_statistics,
                    cnv_caller=model, do_not_plot_copy_number=True)
        messages = [str(x.message) for x in caught]
        self.assertTrue(
            any('does not have any star alleles defined by SNVs/indels' in x
                for x in messages))
        self.assertNotIn('imported-variants.zip', os.listdir(output))
        results = sdk.Archive.from_file(f'{output}/results.zip')
        self.assertEqual(results.data.loc['N0'].Genotype, '*A/*A')
        self.assertEqual(results.data.loc['D0'].Genotype, '*0/*A')


class TestArchiveFileArguments(unittest.TestCase):
    """
    Every public method that accepts an Archive must accept a path too.

    The command line interface only ever passes paths, so a method that
    silently requires an object would break it.
    """

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        t = cls.tmp.name

        vf = vcf_frame([(15990431, 'C', 'T', '0/1:15,15:30'),
                        (16008388, 'A', 'C', '0/1:15,15:30')])
        cls.imported = utils.import_variants('CYP4F2', vf)
        cls.phased = sdk.Archive(
            {'Platform': 'WGS', 'Gene': 'CYP4F2', 'Assembly': 'GRCh37',
             'SemanticType': 'VcfFrame[Phased]'},
            vcf_frame([(15990431, 'C', 'T', '0|1')], fmt='GT'))
        cls.consolidated = utils.create_consolidated_vcf(cls.imported,
                                                         cls.phased)
        cls.alleles = pypgx.predict_alleles(cls.consolidated)
        with no_warnings():
            cls.genotypes = pypgx.call_genotypes(alleles=cls.alleles)
        cls.phenotypes = utils.call_phenotypes(cls.genotypes)
        cls.results = utils.combine_results(genotypes=cls.genotypes,
                                            phenotypes=cls.phenotypes,
                                            alleles=cls.alleles)

        depth_of_coverage, control_statistics, labels = copy_number_fixture(
            gene='GSTT1')
        cls.labels = labels
        cls.read_depth = utils.import_read_depth('GSTT1', depth_of_coverage)
        cls.copy_number = utils.compute_copy_number(cls.read_depth,
                                                    control_statistics)
        cls.cnv_calls = cnv_archive('GSTT1', dict(labels))
        with quiet():
            cls.model = utils.train_cnv_caller(cls.copy_number,
                                               cnv_archive('GSTT1',
                                                           dict(labels)))

        cls.paths = {}
        archives = {
            'imported': cls.imported,
            'phased': cls.phased,
            'consolidated': cls.consolidated,
            'alleles': cls.alleles,
            'genotypes': cls.genotypes,
            'phenotypes': cls.phenotypes,
            'results': cls.results,
            'depth_of_coverage': depth_of_coverage,
            'control_statistics': control_statistics,
            'read_depth': cls.read_depth,
            'copy_number': cls.copy_number,
            'cnv_calls': cls.cnv_calls,
            'model': cls.model,
        }
        with quiet():
            for name, archive in archives.items():
                path = f'{t}/{name}.zip'
                archive.to_file(path)
                cls.paths[name] = path

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_create_consolidated_vcf(self):
        archive = utils.create_consolidated_vcf(self.paths['imported'],
                                                self.paths['phased'])
        self.assertEqual(archive.type, 'VcfFrame[Consolidated]')

    def test_predict_alleles(self):
        archive = pypgx.predict_alleles(self.paths['consolidated'])
        self.assertEqual(archive.data.loc['A'].to_list(),
                         self.alleles.data.loc['A'].to_list())

    def test_call_phenotypes(self):
        archive = utils.call_phenotypes(self.paths['genotypes'])
        self.assertEqual(archive.data.Phenotype.to_list(),
                         self.phenotypes.data.Phenotype.to_list())

    def test_combine_results(self):
        archive = utils.combine_results(
            genotypes=self.paths['genotypes'],
            phenotypes=self.paths['phenotypes'],
            alleles=self.paths['alleles'])
        self.assertEqual(archive.type, 'SampleTable[Results]')

    def test_combine_results_with_cnv_calls(self):
        archive = utils.combine_results(cnv_calls=self.paths['cnv_calls'])
        self.assertEqual(archive.type, 'SampleTable[Results]')
        self.assertEqual(archive.data.CNV.to_dict(), self.labels)

    def test_compare_genotypes(self):
        with quiet() as buffer:
            utils.compare_genotypes(self.paths['results'],
                                    self.paths['results'])
        self.assertIn('Concordance: 1.000', buffer.getvalue())

    def test_count_alleles(self):
        counts = utils.count_alleles(self.paths['results'])
        self.assertEqual(counts.sum(), 2)

    def test_filter_samples(self):
        archive = utils.filter_samples(self.paths['results'], ['A'])
        self.assertEqual(archive.data.index.to_list(), ['A'])

    def test_import_read_depth(self):
        archive = utils.import_read_depth('GSTT1',
                                          self.paths['depth_of_coverage'])
        self.assertEqual(archive.type, 'CovFrame[ReadDepth]')

    def test_compute_copy_number(self):
        archive = utils.compute_copy_number(
            self.paths['read_depth'], self.paths['control_statistics'])
        self.assertEqual(archive.type, 'CovFrame[CopyNumber]')

    def test_predict_cnv(self):
        with temporary_bundle():
            archive = utils.predict_cnv(self.paths['copy_number'],
                                        cnv_caller=self.paths['model'])
        self.assertEqual(archive.data.CNV.to_dict(), self.labels)

    def test_train_cnv_caller(self):
        with quiet():
            archive = utils.train_cnv_caller(self.paths['copy_number'],
                                             self.paths['cnv_calls'])
        self.assertEqual(archive.type, 'Model[CNV]')

    def test_train_cnv_caller_writes_reports(self):
        with tempfile.TemporaryDirectory() as t:
            with quiet():
                utils.train_cnv_caller(
                    self.copy_number, cnv_archive('GSTT1', dict(self.labels)),
                    confusion_matrix=f'{t}/cm.csv',
                    comparison_table=f'{t}/ct.csv')
            matrix = pd.read_csv(f'{t}/cm.csv', index_col=0)
            table = pd.read_csv(f'{t}/ct.csv')
        self.assertEqual(matrix.loc['Normal', 'Normal'], 6)
        self.assertTrue(table.Identical.all())

    def test_test_cnv_caller(self):
        with quiet() as buffer:
            utils.test_cnv_caller(self.paths['model'],
                                  self.paths['copy_number'],
                                  self.paths['cnv_calls'])
        self.assertIn('Accuracy: 1.000', buffer.getvalue())

    def test_call_genotypes(self):
        with no_warnings():
            archive = pypgx.call_genotypes(cnv_calls=self.paths['cnv_calls'])
        self.assertEqual(archive.data.Genotype['N0'], '*A/*A')


#######
# CLI #
#######

class TestCli(unittest.TestCase):

    def test_every_module_is_registered(self):
        from pypgx.cli import commands
        directory = os.path.dirname(
            os.path.abspath(pypgx.cli.__file__))
        expected = sorted(
            x[:-3].replace('_', '-')
            for x in os.listdir(directory)
            if x.endswith('.py') and '__' not in x)
        self.assertEqual(sorted(commands), expected)
        self.assertIn('run-ngs-pipeline', commands)

    def test_every_command_exposes_the_expected_interface(self):
        from pypgx.cli import commands
        for name, command in commands.items():
            with self.subTest(command=name):
                self.assertTrue(hasattr(command, 'create_parser'))
                self.assertTrue(hasattr(command, 'main'))
                self.assertTrue(hasattr(command, 'description'))

    def test_every_parser_can_be_built(self):
        import argparse
        from pypgx.cli import commands
        parser = argparse.ArgumentParser()
        subparsers = parser.add_subparsers(dest='command', metavar='COMMAND',
                                           required=True)
        for command in commands.values():
            command.create_parser(subparsers)
        args = parser.parse_args(['print-metadata', 'archive.zip'])
        self.assertEqual(args.command, 'print-metadata')
        self.assertEqual(args.input, 'archive.zip')

    def test_run_ngs_pipeline_parser_defaults(self):
        import argparse
        from pypgx.cli import commands
        parser = argparse.ArgumentParser()
        subparsers = parser.add_subparsers(dest='command', metavar='COMMAND',
                                           required=True)
        commands['run-ngs-pipeline'].create_parser(subparsers)
        args = parser.parse_args(
            ['run-ngs-pipeline', 'CYP2D6', 'out', '--variants', 'v.vcf.gz'])
        self.assertEqual(args.gene, 'CYP2D6')
        self.assertEqual(args.output, 'out')
        self.assertEqual(args.variants, 'v.vcf.gz')
        self.assertEqual(args.assembly, 'GRCh37')
        self.assertEqual(args.platform, 'WGS')
        self.assertFalse(args.force)
        self.assertIsNone(args.depth_of_coverage)

    def test_version_matches_the_package(self):
        from pypgx.version import __version__
        self.assertRegex(__version__, r'^\d+\.\d+\.\d+')

    def test_main_runs_an_archive_chain(self):
        # Walk the archive-only part of the command line interface end to
        # end. Every main() here is a thin wrapper, which is exactly where a
        # renamed keyword argument would go unnoticed.
        import sys
        from pypgx import __main__
        vf = vcf_frame([(15990431, 'C', 'T', '0|1:15,15:30', '0|0:30,0:30'),
                        (16008388, 'A', 'C', '1|0:15,15:30', '0|0:30,0:30')],
                       samples=('A', 'B'))
        argv = sys.argv
        with tempfile.TemporaryDirectory() as t:
            vcf = bgzipped_vcf(vf, t)
            steps = [
                ['import-variants', 'CYP4F2', vcf, f'{t}/variants.zip'],
                ['predict-alleles', f'{t}/variants.zip', f'{t}/alleles.zip'],
                ['call-genotypes', f'{t}/genotypes.zip',
                 '--alleles', f'{t}/alleles.zip'],
                ['call-phenotypes', f'{t}/genotypes.zip',
                 f'{t}/phenotypes.zip'],
                ['combine-results', f'{t}/results.zip',
                 '--genotypes', f'{t}/genotypes.zip',
                 '--phenotypes', f'{t}/phenotypes.zip',
                 '--alleles', f'{t}/alleles.zip'],
                ['compare-genotypes', f'{t}/results.zip', f'{t}/results.zip',
                 '--verbose'],
                ['filter-samples', f'{t}/results.zip', f'{t}/filtered.zip',
                 'A'],
                ['print-metadata', f'{t}/results.zip'],
                ['print-data', f'{t}/results.zip'],
                ['create-regions-bed', '--genes', 'CYP4F2'],
            ]
            try:
                for step in steps:
                    with self.subTest(command=step[0]):
                        sys.argv = ['pypgx'] + step
                        with quiet(), no_warnings():
                            __main__.main()
            finally:
                sys.argv = argv
            results = sdk.Archive.from_file(f'{t}/results.zip')
            self.assertEqual(results.type, 'SampleTable[Results]')
            self.assertEqual(results.data.loc['A'].Genotype, '*2/*3')
            self.assertEqual(results.data.loc['B'].Genotype, '*1/*1')
            filtered = sdk.Archive.from_file(f'{t}/filtered.zip')
            self.assertEqual(filtered.data.index.to_list(), ['A'])

    def test_main_runs_the_copy_number_commands(self):
        import sys
        from pypgx import __main__
        depth_of_coverage, control_statistics, labels = copy_number_fixture(
            gene='GSTT1')
        argv = sys.argv
        with tempfile.TemporaryDirectory() as t:
            with quiet():
                depth_of_coverage.to_file(f'{t}/doc.zip')
                control_statistics.to_file(f'{t}/stats.zip')
                cnv_archive('GSTT1', dict(labels)).to_file(f'{t}/calls.zip')
            steps = [
                ['import-read-depth', 'GSTT1', f'{t}/doc.zip',
                 f'{t}/read-depth.zip'],
                ['compute-copy-number', f'{t}/read-depth.zip',
                 f'{t}/stats.zip', f'{t}/copy-number.zip'],
                ['train-cnv-caller', f'{t}/copy-number.zip',
                 f'{t}/calls.zip', f'{t}/model.zip',
                 '--confusion-matrix', f'{t}/cm.csv',
                 '--comparison-table', f'{t}/ct.csv'],
                ['test-cnv-caller', f'{t}/model.zip',
                 f'{t}/copy-number.zip', f'{t}/calls.zip'],
                ['predict-cnv', f'{t}/copy-number.zip',
                 f'{t}/cnv-calls.zip', '--cnv-caller', f'{t}/model.zip'],
                ['plot-bam-copy-number', f'{t}/copy-number.zip',
                 '--path', t, '--samples', 'N0', '--fitted'],
                ['plot-bam-read-depth', f'{t}/read-depth.zip',
                 '--path', t, '--samples', 'N0'],
            ]
            try:
                for step in steps:
                    with self.subTest(command=step[0]):
                        sys.argv = ['pypgx'] + step
                        with quiet(), no_warnings(), temporary_bundle():
                            __main__.main()
            finally:
                sys.argv = argv
            calls = sdk.Archive.from_file(f'{t}/cnv-calls.zip')
            self.assertEqual(calls.data.CNV.to_dict(), labels)
            self.assertTrue(os.path.exists(f'{t}/cm.csv'))
            self.assertTrue(os.path.exists(f'{t}/N0.png'))

    def test_main_runs_the_vcf_commands(self):
        import sys
        from pypgx import __main__
        imported = utils.import_variants('CYP4F2', vcf_frame([
            (15990431, 'C', 'T', '0/1:15,15:30'),
            (16008388, 'A', 'C', '0/1:15,15:30'),
        ]))
        phased = sdk.Archive(
            {'Platform': 'WGS', 'Gene': 'CYP4F2', 'Assembly': 'GRCh37',
             'SemanticType': 'VcfFrame[Phased]'},
            vcf_frame([(15990431, 'C', 'T', '0|1')], fmt='GT'))
        argv = sys.argv
        with tempfile.TemporaryDirectory() as t:
            with quiet():
                imported.to_file(f'{t}/imported.zip')
                phased.to_file(f'{t}/phased.zip')
            vcf = bgzipped_vcf(
                vcf_frame([(15990431, 'C', 'T', '0|1:15,15:30'),
                           (16008388, 'A', 'C', '1|0:15,15:30')]), t)
            steps = [
                ['create-consolidated-vcf', f'{t}/imported.zip',
                 f'{t}/phased.zip', f'{t}/consolidated.zip'],
                ['plot-vcf-allele-fraction', f'{t}/imported.zip',
                 '--path', t],
                ['plot-vcf-read-depth', 'CYP4F2', vcf, '--path', t],
                ['run-chip-pipeline', 'CYP4F2', f'{t}/chip', vcf],
                ['run-long-read-pipeline', 'CYP4F2', f'{t}/longread', vcf],
                ['run-ngs-pipeline', 'CYP4F2', f'{t}/ngs',
                 '--variants', vcf, '--do-not-plot-allele-fraction'],
            ]
            try:
                for step in steps:
                    with self.subTest(command=step[0]):
                        sys.argv = ['pypgx'] + step
                        with quiet(), no_warnings():
                            __main__.main()
            finally:
                sys.argv = argv
            consolidated = sdk.Archive.from_file(f'{t}/consolidated.zip')
            self.assertEqual(consolidated.type, 'VcfFrame[Consolidated]')
            for name in ['chip', 'longread', 'ngs']:
                self.assertTrue(os.path.exists(f'{t}/{name}/results.zip'),
                                msg=name)

    def test_main_runs_plot_cn_af(self):
        import sys
        from pypgx import __main__
        depth_of_coverage, control_statistics, _ = copy_number_fixture(
            gene='GSTT1', normal=1, deleted=1)
        read_depth = utils.import_read_depth('GSTT1', depth_of_coverage)
        copy_number = utils.compute_copy_number(read_depth,
                                                control_statistics)
        chrom = common.parse_region(pypgx.get_region('GSTT1'))[0]
        _, start, _ = common.parse_region(pypgx.get_region('GSTT1'))
        imported = utils.import_variants(
            'GSTT1',
            vcf_frame([(start + 100, 'C', 'T', '0/1:15,15:30',
                        '0/1:20,10:30')],
                      samples=('N0', 'D0'), chrom=chrom))
        argv = sys.argv
        with tempfile.TemporaryDirectory() as t:
            with quiet():
                copy_number.to_file(f'{t}/cn.zip')
                imported.to_file(f'{t}/iv.zip')
            try:
                sys.argv = ['pypgx', 'plot-cn-af', f'{t}/cn.zip',
                            f'{t}/iv.zip', '--path', t, '--samples', 'N0']
                with quiet(), no_warnings():
                    __main__.main()
            finally:
                sys.argv = argv
            self.assertTrue(os.path.exists(f'{t}/N0.png'))

    def test_main_dispatches_to_a_command(self):
        import sys
        from pypgx import __main__
        argv = sys.argv
        try:
            sys.argv = ['pypgx', 'print-metadata',
                        'test-data/CYP4F2-GRCh37.zip']
            with quiet() as buffer:
                __main__.main()
        finally:
            sys.argv = argv
        self.assertIn('Gene=CYP4F2', buffer.getvalue())

    def test_main_requires_a_command(self):
        import sys
        from pypgx import __main__
        argv = sys.argv
        try:
            sys.argv = ['pypgx']
            with contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    __main__.main()
        finally:
            sys.argv = argv

    def test_entry_point(self):
        import subprocess
        import sys
        result = subprocess.run(
            [sys.executable, '-m', 'pypgx', 'print-metadata',
             'test-data/CYP4F2-GRCh37.zip'],
            capture_output=True, text=True, cwd=os.path.dirname(
                os.path.abspath(__file__)))
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        self.assertIn('Gene=CYP4F2', result.stdout)

    def test_entry_point_version(self):
        import subprocess
        import sys
        result = subprocess.run(
            [sys.executable, '-m', 'pypgx', '--version'],
            capture_output=True, text=True)
        from pypgx.version import __version__
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        self.assertIn(__version__, result.stdout)

    def test_entry_point_requires_a_command(self):
        import subprocess
        import sys
        result = subprocess.run(
            [sys.executable, '-m', 'pypgx'],
            capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)


if __name__ == '__main__':
    unittest.main()

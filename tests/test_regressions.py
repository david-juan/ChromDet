"""Manufactured fixtures for half-open intervals, sample identity and tool failures.

Run: python3 -m unittest discover -s tests -v
CHROMDET_ROOT may select a disposable baseline checkout for negative controls.
"""
import concurrent.futures
import math
import os
import random
import re
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
import unittest

ROOT = Path(os.environ.get('CHROMDET_ROOT', Path(__file__).resolve().parents[1]))


def run(*args, **kwargs):
    return subprocess.run([str(x) for x in args], text=True, capture_output=True,
                          timeout=60, **kwargs)


class ScratchTest(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory(prefix="chromdet test '")
        self.addCleanup(self.scratch.cleanup)
        self.directory = Path(self.scratch.name)

    def executable(self, name, text):
        path = self.directory / name
        path.write_text(text)
        path.chmod(0o755)
        return path


@unittest.skipUnless(shutil.which('bedtools'), 'bedtools required')
class PreprocessingTests(ScratchTest):
    def prepare(self, rows, autosomal='F', minimum='1', master=False, extra=()):
        for i in range(4):
            (self.directory / f's{i}.bed').write_text(''.join(
                f'{chrom}\t{start}\t{end}\t{states[i]}\n'
                for chrom, start, end, states in rows))
        script = 'run_S3det_analysis.pl' if master else 'prepare_S3det_analysis.pl'
        result = run('perl', ROOT / 'scripts' / script, '-d', self.directory,
                     '-h', autosomal, '-r', minimum, *extra)
        return result

    def records(self):
        lines = (self.directory / 'samples_collapsed_filtered.tab').read_text().splitlines()
        return [line.split('\t') for line in lines[1:]]

    def test_merged_endpoint_final_record_and_fasta_alignment(self):
        result = self.prepare([('chr1', 0, 400, 'AABB'),
                               ('chr1', 400, 600, 'ABAB'),
                               ('chr1', 600, 800, 'ABBA')])
        self.assertEqual(result.returncode, 0, result.stderr)
        records = self.records()
        self.assertEqual([r[:3] for r in records],
                         [['chr1', '0', '400'], ['chr1', '400', '600'], ['chr1', '600', '800']])
        # Every retained interval corresponds to one alignment column in every sample.
        lines = (self.directory / 'samples_collapsed_filtered.fa').read_text().splitlines()
        self.assertEqual(len(lines), 8)
        self.assertTrue(all(len(seq) == 3 for seq in lines[1::2]))
        names = [name[1:] for name in lines[::2]]
        for column, record in enumerate(records):
            states = record[3].split('|')
            for i, name in enumerate(names):
                original_index = int(name[1])
                expected = ['AABB', 'ABAB', 'ABBA'][column][original_index]
                self.assertEqual(states[i], expected)

    def test_gaps_are_not_merged(self):
        result = self.prepare([('chr1', 0, 200, 'AABB'), ('chr1', 400, 600, 'AABB')])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual([r[:3] for r in self.records()],
                         [['chr1', '0', '200'], ['chr1', '400', '600']])

    def test_chromosome_switch(self):
        rows = [('chr1', 0, 200, 'AABB'), ('chrX', 0, 200, 'ABAB')]
        for flag, expected in [('T', ['chr1']), ('F', ['chr1', 'chrX'])]:
            result = self.prepare(rows, autosomal=flag)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual([r[0] for r in self.records()], expected)

    def test_pattern_frequency_counts_terminal_region(self):
        result = self.prepare([('chr1', 0, 200, 'AABB'), ('chr1', 400, 600, 'AABB')], minimum='2')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.records()), 2)

    def test_master_passes_chromosome_flag_and_stops_on_engine_failure(self):
        engine = self.directory / 'engine'
        engine.mkdir()
        sentinel = engine / 'called'
        exe = engine / 'S3det_v2.4.exe'
        exe.write_text('#!/usr/bin/perl\nuse FindBin;\nopen my $f, ">", "$FindBin::Bin/called"; print $f "yes"; exit 9;\n')
        exe.chmod(0o755)
        result = self.prepare([('chr1', 0, 200, 'AABB'), ('chrX', 0, 200, 'ABAB')],
                              master=True, extra=('-s', engine))
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue(sentinel.exists(), result.stderr)
        self.assertEqual([r[0] for r in self.records()], ['chr1', 'chrX'])

    def test_master_retires_earlier_tables_when_preprocessing_fails(self):
        tools = self.directory / 'tools'
        tools.mkdir()
        exe = tools / 'bedtools'
        exe.write_text('#!/bin/sh\nexit 7\n')
        exe.chmod(0o755)
        earlier = self.directory / 'samples_collapsed_filtered_CDRs.tsv'
        earlier.write_text('earlier run\n')
        result = self.prepare([('chr1', 0, 200, 'AABB')], master=True, extra=('-b', tools))
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(earlier.exists())
        self.assertEqual((self.directory / 'samples_collapsed_filtered_CDRs.tsv.stale').read_text(),
                         'earlier run\n')

    def test_intersect_failure_is_not_masked_by_downstream_processing(self):
        tools = self.directory / 'tools'
        tools.mkdir()
        exe = tools / 'bedtools'
        exe.write_text('#!/bin/sh\nif [ "$1" = makewindows ]; then\n'
                       'printf "chr1\\t0\\t200\\tA\\n"\nelse\nexit 7\nfi\n')
        exe.chmod(0o755)
        result = self.prepare([('chr1', 0, 200, 'AABB')], extra=('-b', tools))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('bedtools failed', result.stderr)
        self.assertFalse((self.directory / 'samples_collapsed_filtered.fa').exists())


class FailureAndParserTests(ScratchTest):
    def test_master_stops_before_engine_after_preprocessing_failure(self):
        result = run('perl', ROOT / 'scripts/run_S3det_analysis.pl',
                     '-d', self.directory / 'absent', '-s', self.directory / 'missing')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Preprocessing failed', result.stderr)
        self.assertNotIn('S3det execution', result.stderr)

    # A complete minimal engine report for two samples, in the engine's own line formats.
    # One axis is selected and one coordinate printed, so the selected value ends its line.
    COMPLETE = ('UI: Initial number of positions: 1\n'
                'UI: Final number of positions after removing gappy columns: 1\n'
                'SeqCoord:\ts1\t0.1\nSeqCoord:\ts2\t0.2\n'
                'UI: Number of axes selected: 1\n'
                'UI: Percentage of initial variance considered informative: 90 %\n'
                'UI: Percentage of variance explained by the axis 1  (selected): 90 %\n'
                'SC: YES\nUI: Number of groups selected: 2\nCL: s1\t2\nCL: s2\t1\n'
                'GD: YES\nPR: YES\nRE: 1 x x x 1_vs_2\n')
    INDEX = '#Chr\tStart\tEnd\ts1|s2\ts1|s2\nchr1\t0\t200\tA|B\t1|2\n'
    TABLES = ('input_chromatin_space.tsv', 'input_CDRs.tsv')

    def interface(self, report, index=INDEX, exit_status=0):
        """Run S3det_interface.pl against a stub engine that writes `report`, then exits."""
        (self.directory / 'report.txt').write_text(report)
        self.executable('S3det_v2.4.exe', f'''#!/usr/bin/perl
my %a = @ARGV; open my $f, '>', $a{{'-o'}} or die $!;
use FindBin; open my $r, '<', "$FindBin::Bin/report.txt" or die $!; print {{$f}} <$r>; exit {exit_status};
''')
        (self.directory / 'input.fa').write_text('>s1\nK\n>s2\nV\n')
        (self.directory / 'input.tab').write_text(index)
        return run('perl', ROOT / 'scripts/S3det_interface.pl', '-d', self.directory,
                   '-s', self.directory, '-f', 'input.fa', '-x', 'input.tab')

    def assertNoTablesOrTemporaries(self):
        self.assertEqual(list(self.directory.glob('*.tsv*')), [])
        self.assertEqual(list(self.directory.glob('.input_*')), [])

    def table(self, name):
        return [r.split('\t') for r in (self.directory / name).read_text().splitlines()]

    def test_cdr_schema_and_sample_reordering(self):
        result = self.interface(self.COMPLETE)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table('input_CDRs.tsv'),
                         [['#Chr', 'Start', 'End', 'ClustersSplit', 's2', 's1'],
                          ['chr1', '0', '200', '1_vs_2', 'B', 'A']])

    def test_space_table_keeps_each_sample_on_one_row(self):
        # H4: the selected coordinate ends its engine line; its line ending must not split the row.
        result = self.interface(self.COMPLETE)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table('input_chromatin_space.tsv'),
                         [['#Sample', 'PC1 (90%)', 'Cluster'],
                          ['s2', '0.2', 'Cluster_1'], ['s1', '0.1', 'Cluster_2']])

    def test_incomplete_engine_output_writes_no_tables(self):
        # H1: an engine that exits 0 without finishing must not yield result tables.
        cases = {'stops before clustering': self.COMPLETE.split('SC: YES')[0],
                 'no selected axis': self.COMPLETE.replace('UI: Number of axes selected: 1\n', ''),
                 'sample without cluster': self.COMPLETE.replace('CL: s2\t1\n', ''),
                 'too few groups': self.COMPLETE.replace('GD: YES', 'GD: NO')}
        base = self.directory
        for name, report in cases.items():
            with self.subTest(name):
                self.directory = base / name.replace(' ', '_')  # isolated: no state from other cases
                self.directory.mkdir()
                result = self.interface(report)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(list(self.directory.glob('*.tsv')), [])

    def test_samples_removed_by_engine_stop_the_run(self):
        # H3: the engine dropped s2, so the two tables would describe different sample sets.
        report = 'OUT: s2\n' + self.COMPLETE.replace('SeqCoord:\ts2\t0.2\n', '').replace('CL: s2\t1\n', '')
        result = self.interface(report)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('outliers', result.stderr)
        self.assertIn('s2', result.stderr)
        self.assertEqual(list(self.directory.glob('*.tsv')), [])

    def test_invalid_values_write_no_tables(self):
        # Numbers, group counts and CDR rows are all checked before either table is opened.
        c, i = self.COMPLETE, self.INDEX
        cases = {'coordinate nan': (c.replace('s1\t0.1', 's1\tnan'), i),
                 'coordinate text': (c.replace('s1\t0.1', 's1\tabc'), i),
                 'variance inf': (c.replace(': 90 %', ': inf %'), i),
                 'variance above 100': (c.replace(': 90 %', ': 150 %'), i),
                 'group count': (c.replace('groups selected: 2', 'groups selected: 3'), i),
                 'group label': (c.replace('CL: s1\t2', 'CL: s1\t3'), i),
                 'CDR position past the index': (c.replace('RE: 1 ', 'RE: 2 '), i),
                 'CDR position zero': (c.replace('RE: 1 ', 'RE: 0 '), i),
                 'CDR state count': (c, i.replace('A|B\t', 'A|B|C\t')),
                 'alignment length': (c.replace('positions: 1\n', 'positions: 2\n', 1), i)}
        base = self.directory
        for name, (report, index) in cases.items():
            with self.subTest(name):
                self.directory = base / name.replace(' ', '_')  # isolated: no state from other cases
                self.directory.mkdir()
                result = self.interface(report, index)
                self.assertNotEqual(result.returncode, 0)
                self.assertNoTablesOrTemporaries()

    def test_variances_must_be_per_axis(self):
        two_axes = (self.COMPLETE
                    .replace('SeqCoord:\ts1\t0.1\nSeqCoord:\ts2\t0.2\n',
                             'SeqCoord:\ts1\t0.1\t0.3\nSeqCoord:\ts2\t0.2\t0.4\n')
                    .replace('axes selected: 1', 'axes selected: 2')
                    .replace('considered informative: 90 %', 'considered informative: 100 %')
                    .replace('axis 1  (selected): 90 %\n',
                             'axis 1  (selected): 60 %\n'
                             'UI: Percentage of variance explained by the axis 2  (selected): {second} %\n'))
        base = self.directory
        self.directory = base / 'per_axis'
        self.directory.mkdir()
        result = self.interface(two_axes.format(second=40))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table('input_chromatin_space.tsv')[0], ['#Sample', 'PC1 (60%)', 'PC2 (40%)', 'Cluster'])
        self.directory = base / 'cumulative'
        self.directory.mkdir()
        result = self.interface(two_axes.format(second=100))   # 60 % and 100 %: a running sum
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('sum to', result.stderr)
        self.assertNoTablesOrTemporaries()

    def test_failed_rerun_retires_earlier_tables(self):
        # Earlier tables must not look like results of a failed rerun; they are renamed, never deleted.
        self.assertEqual(self.interface(self.COMPLETE).returncode, 0)
        first = {name: (self.directory / name).read_text() for name in self.TABLES}
        result = self.interface(self.COMPLETE, exit_status=3)             # the engine fails
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('renamed', result.stderr)
        for name in self.TABLES:
            self.assertFalse((self.directory / name).exists())
            self.assertEqual((self.directory / f'{name}.stale').read_text(), first[name])
        self.assertEqual(self.interface(self.COMPLETE).returncode, 0)     # a success publishes anew
        self.assertEqual(len(list(self.directory.glob('*.stale*'))), 2)
        result = self.interface(self.COMPLETE.replace('s1\t0.1', 's1\tnan'))  # validation fails
        self.assertNotEqual(result.returncode, 0)
        for name in self.TABLES:
            self.assertFalse((self.directory / name).exists())
            self.assertTrue((self.directory / f'{name}.stale').exists())   # the older copy is kept
            self.assertTrue((self.directory / f'{name}.stale.2').exists())
        self.assertEqual(list(self.directory.glob('.input_*')), [])


@unittest.skipUnless(shutil.which('Rscript'), 'Rscript required')
class RTests(ScratchTest):
    def test_every_sample_is_used(self):
        (self.directory / 'tmp_Wilcoxon_test_input.txt').write_text('0\t100\n1\t2\n4\t5\n9\t10\n')
        result = run('Rscript', ROOT / 'S3Det_modified/S3det_Wilcoxon_test.R', self.directory)
        self.assertEqual(result.returncode, 0, result.stderr)
        observed = float((self.directory / 'tmp_Wilcoxon_test_output.txt').read_text())
        reference = run('Rscript', '-e',
                        'options(digits=17); a<-c(0,1,4,9); b<-c(100,2,5,10); '
                        'cat(wilcox.test(a,b,alternative="less",exact=TRUE)$p.value,"\\n"); '
                        'cat(wilcox.test(a[-1],b[-1],alternative="less",exact=TRUE)$p.value)')
        self.assertEqual(reference.returncode, 0, reference.stderr)
        all_rows, dropped_row = map(float, reference.stdout.split())
        self.assertAlmostEqual(observed, all_rows, places=14)
        self.assertFalse(math.isclose(observed, dropped_row, abs_tol=1e-8))

    def test_invalid_matrix_is_rejected(self):
        (self.directory / 'tmp_Wilcoxon_test_input.txt').write_text('NaN\t1\n2\t3\n')
        result = run('Rscript', ROOT / 'S3Det_modified/S3det_Wilcoxon_test.R', self.directory)
        self.assertNotEqual(result.returncode, 0)


@unittest.skipUnless(shutil.which('g++'), 'C++ compiler required')
class WilcoxonProcessTests(ScratchTest):
    def setUp(self):
        super().setUp()
        header = (ROOT / 'S3Det_modified/S3det_v2.4.h').read_text()
        # Compile the actual producer/consumer against a minimal Matrix interface;
        # this isolates process behavior from the legacy numerical dependencies.
        start = header.index('// Quote a literal path')
        end = header.index('//**************************************************************************************************************************************\nvoid kmeans(', start)
        source = '''#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <unistd.h>
#include <cerrno>
#include <cstring>
#include <sys/wait.h>
using namespace std;
struct Matrix {
    int Nrows() const { return 4; }
    int Ncols() const { return 3; }
    const double* operator[](int i) const {
        static const double values[4][3] = {{1,2,3},{2,3,4},{3,4,5},{4,5,6}};
        return values[i];
    }
};
''' + header[start:end] + '''
int main(int argc, char **argv) {
    double *p = NULL; int error = 0; string failure;
    Wilcoxon_test(argv[1], Matrix(), argv[2], argv[3], p, 3, error, &failure);
    if (error) { cerr << "FAILURE: " << failure << endl; return 7; }
    cout << setprecision(17) << p[0] << " " << p[1] << endl;
    delete[] p;
}
'''
        cpp = self.directory / 'probe.cpp'
        cpp.write_text(source)
        self.binary = self.directory / 'probe'
        built = run('g++', '-std=c++11', cpp, '-o', self.binary)
        self.assertEqual(built.returncode, 0, built.stderr)
        (self.directory / 'S3det_Wilcoxon_test.R').write_text('# stub stdin\n')
        self.runner = self.executable("R 'runner", '''#!/usr/bin/env python3
import os, pathlib, sys, time
work = pathlib.Path(sys.argv[-1])
rows = [[float(v) for v in line.split()] for line in
        (work / 'tmp_Wilcoxon_test_input.txt').read_text().splitlines()]
assert rows == [[9,13,14],[16,25,29],[25,41,50],[36,61,77]], rows
assert work != pathlib.Path(os.environ['PARENT_WORK'])
time.sleep(0.1)
mode = os.environ.get('MODE', 'good')
if mode == 'fail': sys.exit(12)
content = {'good':'0.2\\n0.4\\n', 'short':'0.2\\n', 'extra':'0.2\\n0.4\\n0.6\\n',
           'nan':'NaN\\n0.4\\n', 'range':'1.2\\n0.4\\n', 'malformed':'bad\\n'}[mode]
(work / 'tmp_Wilcoxon_test_output.txt').write_text(content)
''')

    def invoke(self, mode='good', runner=None, tmp=None):
        return run(self.binary, runner or self.runner, tmp or self.directory, self.directory,
                   env=dict(os.environ, MODE=mode, PARENT_WORK=str(self.directory)))

    def test_concurrent_calls_are_isolated_and_cleaned(self):
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(lambda _: self.invoke(), range(4)))
        for result in results:
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(list(map(float, result.stdout.split())), [0.2, 0.4])
        self.assertEqual(list(self.directory.glob('chromdet-wilcoxon-*')), [])

    def test_setup_failures_name_the_step(self):
        missing = self.directory / 'no such directory'
        result = self.invoke(tmp=missing)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(f'cannot create a temporary directory in {missing}', result.stderr)
        result = self.invoke(runner=self.directory / 'no-such-R')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('could not be started', result.stderr)

    @unittest.skipUnless(shutil.which('R') and shutil.which('Rscript'), 'R required')
    def test_real_R_roundtrip(self):
        result = run(self.binary, shutil.which('R'), self.directory,
                     ROOT / 'S3Det_modified')
        self.assertEqual(result.returncode, 0, result.stderr)
        reference = run('Rscript', '-e',
                        'options(digits=17); a<-c(9,16,25,36); b<-c(13,25,41,61); '
                        'c<-c(14,29,50,77); '
                        'cat(wilcox.test(a,b,alternative="less",exact=TRUE)$p.value," ",'
                        'wilcox.test(b,c,alternative="less",exact=TRUE)$p.value)')
        self.assertEqual(reference.returncode, 0, reference.stderr)
        for observed, expected in zip(map(float, result.stdout.split()),
                                      map(float, reference.stdout.split())):
            self.assertAlmostEqual(observed, expected, places=14)
        self.assertEqual(list(self.directory.glob('chromdet-wilcoxon-*')), [])

    def test_failures_and_malformed_outputs_are_rejected(self):
        # An old shared result must never rescue a failed invocation.
        (self.directory / 'tmp_Wilcoxon_test_output.txt').write_text('0.2\n0.4\n')
        for mode in ['fail', 'short', 'extra', 'nan', 'range', 'malformed']:
            with self.subTest(mode=mode):
                result = self.invoke(mode)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('exited with status 12' if mode == 'fail'
                              else 'did not produce the expected p-values', result.stderr)
                self.assertEqual(list(self.directory.glob('chromdet-wilcoxon-*')), [])
        self.assertTrue((self.directory / 'tmp_Wilcoxon_test_output.txt').exists())


@unittest.skipUnless(shutil.which('g++'), 'C++ compiler required')
class SubsetTests(ScratchTest):
    def test_boolean_output_arguments(self):
        source = self.directory / 'subset_probe.cpp'
        source.write_text(r'''#include <cassert>
#include "subset.H"
int main() {
    int mantissa, exponent;
    bool error = true;
    dec_div(1, 0, 2, 0, 6, &mantissa, &exponent, &error);
    assert(!error && mantissa == 5 && exponent == -1);
    dec_div(1, 0, 0, 0, 6, &mantissa, &exponent, &error);
    assert(error);
    int hi[1] = {0}, lo[1] = {1}, a[1];
    bool more = false;
    index_next1(1, hi, a, &more);
    assert(!more);
    index_next2(1, lo, hi, a, &more);
    assert(!more);
}
''')
        executable = self.directory / 'subset_probe'
        result = run('g++', '-std=c++11', '-I' + str(ROOT / 'S3Det_modified/Subset_library'),
                     source, ROOT / 'S3Det_modified/Subset_library/subset.C', '-o', executable)
        self.assertEqual(result.returncode, 0, result.stderr)
        result = run(executable)
        self.assertEqual(result.returncode, 0, result.stderr)


@unittest.skipUnless(os.environ.get('CHROMDET_ENGINE') and shutil.which('bedtools')
                     and shutil.which('R'), 'Set CHROMDET_ENGINE to a built S3det directory')
class EngineIntegrationTests(ScratchTest):
    def test_nine_sample_pipeline_with_automatic_axes(self):
        # Three known groups, three replicates each. Periodic replicate variation
        # gives nonzero within-group variation without changing the group signal.
        for group in range(3):
            for replicate in range(3):
                rows = []
                for position in range(120):
                    state = 'ABC'[(group + position) % 3]
                    if position % 17 == replicate:
                        state = 'D'
                    rows.append(f'chr1\t{position*200}\t{(position+1)*200}\t{state}\n')
                (self.directory / f'g{group}_r{replicate}.bed').write_text(''.join(rows))
        result = run('perl', ROOT / 'scripts/run_S3det_analysis.pl', '-d', self.directory,
                     '-r', '1', '-s', os.environ['CHROMDET_ENGINE'])
        self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
        space = (self.directory / 'samples_collapsed_filtered_chromatin_space.tsv').read_text().splitlines()
        rows = [row.split('\t') for row in space[1:]]
        self.assertEqual(len(rows), 9)
        self.assertEqual(len(set(row[-1] for row in rows)), 3)
        assigned = {}
        for row in rows:
            group = row[0].split('_')[0]
            self.assertTrue(all(math.isfinite(float(x)) for x in row[1:-1]))
            self.assertTrue(group not in assigned or assigned[group] == row[-1])
            assigned[group] = row[-1]
        self.assertEqual(len(set(assigned.values())), 3)
        cdrs = [row.split('\t') for row in
                (self.directory / 'samples_collapsed_filtered_CDRs.tsv').read_text().splitlines()]
        self.assertGreater(len(cdrs), 1)
        self.assertTrue(all(len(row) == 13 for row in cdrs))
        for row in cdrs[1:]:
            self.assertLess(int(row[1]), int(row[2]))
            self.assertTrue(set(row[4:]).issubset(set('ABCD')))

    def engine(self, sequences, *options, env=None):
        """Run the built engine on an alignment; it reads conf.h from its own directory."""
        fasta = self.directory / 'probe.fa'
        fasta.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in sequences))
        engine = os.environ['CHROMDET_ENGINE']
        return run(Path(engine) / 'S3det_v2.4.exe', '-i', fasta, '-o', self.directory / 'probe.s3',
                   *options, cwd=engine, env=env)

    def test_40k_column_alignment_meets_runtime_budget(self):
        # 40,000 columns with -v, as the wrapper runs the engine, within an absolute 30-s budget.
        # The previous engine needed 37 s for half this length; the corrected one needs about 2 s.
        # One length and a deadline detect the former quadratic slowdown; they do not measure scaling.
        rng = random.Random(0)
        groups = (0, 0, 0, 1, 1, 1, 2, 2, 2)
        columns = [['KVgij'[(g + p + rng.randint(0, 1) * (p % 3 == 0)) % 5] for g in groups]
                   for p in range(40000)]
        sequences = [(f's{i}', ''.join(c[i] for c in columns)) for i in range(9)]
        start = time.monotonic()
        result = self.engine(sequences, '-v')
        self.assertEqual(result.returncode, 0, result.stdout[-2000:])
        self.assertLess(time.monotonic() - start, 30)

    def write_unequal_groups(self, path):
        path.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in self.unequal_groups()))
        return path

    def test_cluster_coordinates_print_only_available_axes(self):
        # Under -v the engine printed ten ClusCoord values whatever the number of axes, reading before the
        # start of the cluster-coordinate matrix when fewer than ten exist: a heap-buffer-overflow under
        # AddressSanitizer (`make check-asan`) and an occasional SIGBUS otherwise. Each line must now hold
        # min(10, axes) values, and each must equal its cluster's mean sample coordinate divided by
        # sqrt(lambda) on that axis; lambda = (Q-1)/Q * sqrt(mean squared sample coordinate) in this
        # (legacy Greenacre) analysis. Cluster names list their groups (Cluster_1_3_ is the union of 1 and 3).
        # -r 100 keeps residue selection away from the zero-count case (a separate out-of-bounds read, fixed and
        # tested in test_residue_selection_counts_and_ties_at_the_cutoff), so that this test checks the cluster
        # bound alone; -r affects only residue selection, not any coordinate.
        def by_columns(columns):
            return [(f's{i}', ''.join(c[i] for c in columns)) for i in range(len(columns[0]))]
        rng = random.Random(3)
        many = []
        while len(many) < 120:                       # 14 samples in three groups, 13 axes
            base = [rng.choice('KVD') for _ in range(3)]
            column = ''.join(rng.choice('KVD') if rng.random() < 0.5 else base[i % 3] for i in range(14))
            if len(set(column)) > 1:
                many.append(column)
        cases = {1: by_columns(['KKKVVV'] * 6 + ['KKKKKK'] * 6),   # two groups of identical samples
                 4: by_columns(['KKKKVVVVVVVV', 'KKKKKKKKVVVV', 'KVKVKVKVKVKK', 'KKVVKKVVKVVV']),
                 8: self.unequal_groups(),
                 10: by_columns(many)}                 # more than ten axes: ten printed, as before
        for printed_axes, sequences in cases.items():
            with self.subTest(axes=printed_axes):
                result = self.engine(sequences, '-v', '-x', '1', '-s', '0', '-r', '100')
                self.assertEqual(result.returncode, 0, (result.stdout + result.stderr)[-3000:])
                self.assertNotIn('AddressSanitizer', result.stderr)
                report = (self.directory / 'probe.s3').read_text().splitlines()
                samples = {f[1]: [float(v) for v in f[2:]]
                           for f in (l.split('\t') for l in report if l.startswith('SeqCoord:'))}
                member = {l[4:].split('\t')[0]: int(l.split('\t')[1]) for l in report if l.startswith('CL: ')}
                clusters = [l.split('\t') for l in report if l.startswith('ClusCoord:')]
                N, Q = len(sequences), len(sequences[0][1])
                self.assertEqual({len(v) for v in samples.values()}, {printed_axes})
                self.assertTrue(clusters)
                lam = [(Q - 1) / Q * (sum(v[a] ** 2 for v in samples.values()) / N) ** 0.5
                       for a in range(printed_axes)]
                for fields in clusters:
                    values = [float(v) for v in fields[2:]]
                    self.assertEqual(len(values), printed_axes, fields)
                    groups = {int(g) for g in re.findall(r'\d+', fields[1])}
                    inside = [samples[s] for s, g in member.items() if g in groups]
                    for a in range(printed_axes):
                        scale = max(abs(v[a]) for v in samples.values()) / lam[a] ** 0.5
                        expected = sum(v[a] for v in inside) / len(inside) / lam[a] ** 0.5
                        self.assertAlmostEqual(values[a], expected, delta=1e-4 * abs(expected) + 1e-5 * scale)

    def test_residue_selection_counts_and_ties_at_the_cutoff(self):
        # Residue selection per cluster (SDP step): elements are ranked by distance to the cluster (equal
        # distances share a rank); the first floor(elements x r/100) are selected, then every element tied with
        # the last selected one (ties at the cutoff). When that count is 0, nothing is selected: there is no
        # cutoff, so there is no tie to extend. The engine used to compare elements_array[-1] with the first
        # element in that case, an out-of-bounds read whose outcome depended on memory outside the array
        # (heap-buffer-overflow under `make check-asan`). An SDP needs a selected residue in both clusters and an
        # average rank <= 10. Two groups of four samples (A = s0-s3, B = s4-s7); duplicated columns give exact
        # ties. Rankings, selections and SDPs below were derived by hand from these rules.
        designs = {
            'graded8': ['KKKKVVVV'] * 3 + ['KKKVVVVV'] * 2 + ['KKKKKVVV'] * 2 + ['KKVVVVVV'] + ['KKKKKKVV'] + ['KVKVKVKV'],
            'graded8c': ['KKKKVVVV'] + ['KKKVVVVV'] * 2 + ['KKKKKVVV'] * 2 + ['KKVVVVVV'] + ['KKKKKKVV'] + ['KVKVKVKV'],
        }
        rankings = {   # rank -> elements (position and state) of each cluster's full ranking
            'graded8': {'A': {1: {'1K', '2K', '3K'}, 2: {'4K', '5K'}, 3: {'8K'}, 4: {'6K', '7K'}},
                        'B': {1: {'1V', '2V', '3V'}, 2: {'6V', '7V'}, 3: {'9V'}, 4: {'4V', '5V'}}},
            'graded8c': {'A': {1: {'1K'}, 2: {'4K', '5K'}, 3: {'2K', '3K'}, 4: {'6K'}},
                         'B': {1: {'1V'}, 2: {'2V', '3V'}, 3: {'4V', '5V'}, 4: {'7V'}}},
        }
        cases = [  # design, r, count = floor(elements x r/100), selected in A, selected in B, SDPs {position: average rank}
            ('graded8', 10, 0, set(), set(), {}),                                              # zero: nothing
            ('graded8', 20, 1, {'1K', '2K', '3K'}, {'1V', '2V', '3V'}, {1: 1, 2: 1, 3: 1}),   # one, ties added
            ('graded8', 50, 4, {'1K', '2K', '3K', '4K', '5K'}, {'1V', '2V', '3V', '6V', '7V'}, {1: 1, 2: 1, 3: 1}),
            ('graded8', 75, 6, {'1K', '2K', '3K', '4K', '5K', '8K'}, {'1V', '2V', '3V', '6V', '7V', '9V'},
             {1: 1, 2: 1, 3: 1}),                                                              # several, no tie
            ('graded8c', 10, 0, set(), set(), {}),                                             # zero: nothing
            ('graded8c', 20, 1, {'1K'}, {'1V'}, {1: 1}),                                       # exactly one
            ('graded8c', 40, 2, {'1K', '4K', '5K'}, {'1V', '2V', '3V'}, {1: 1}),               # two, tie added
            ('graded8c', 50, 3, {'1K', '4K', '5K'}, {'1V', '2V', '3V'}, {1: 1}),               # three, no tie
        ]
        for design, r, count, want_a, want_b, want_sdps in cases:
            with self.subTest(design=design, r=r):
                columns = designs[design]
                sequences = [(f's{i}', ''.join(c[i] for c in columns)) for i in range(8)]
                result = self.engine(sequences, '-v', '-x', '1', '-s', '0', '-r', str(r))
                self.assertEqual(result.returncode, 0, (result.stdout + result.stderr)[-3000:])
                self.assertNotIn('AddressSanitizer', result.stderr)
                lines = (self.directory / 'probe.s3').read_text().splitlines()
                member = {l[4:].split('\t')[0]: l.split('\t')[1] for l in lines if l.startswith('CL: ')}
                self.assertEqual({member[f's{i}'] for i in range(4)}, {member['s0']})       # A is one cluster
                names = {'A': f"Cluster_{member['s0']}", 'B': f"Cluster_{member['s4']}"}
                ranked, totals = {}, {}
                for k, l in enumerate(lines):
                    if l.startswith('Cluster_name\t'):
                        name = lines[k + 1].split('\t')[0]
                        rows = []
                        for row in lines[k + 3:]:
                            if not row[:1].isdigit():
                                break
                            rows.append(row.split('\t'))
                        ranked[name] = {}
                        for rank, position, state, _ in rows:
                            ranked[name].setdefault(int(rank), set()).add(position + state)
                selected = {n: set() for n in names.values()}
                for l in lines:
                    f = l.split('\t')
                    if l.startswith('RCS: Cluster_') and not l.startswith('RCS: Cluster_name'):
                        totals[f[0][5:]] = (int(f[2]), int(f[3]))
                    if l.startswith('RCL: Cluster_') and not l.startswith('RCL: Cluster_name'):
                        selected[f[0][5:]].add(f[2] + f[3])
                sdps = {int(l[4:].split('\t')[0]): float(l.split('\t')[1]) for l in lines if l.startswith('RE: ')}
                for side, want in (('A', want_a), ('B', want_b)):
                    elements = sum(len(v) for v in rankings[design][side].values())
                    self.assertEqual(ranked[names[side]], rankings[design][side])
                    self.assertEqual(elements * r // 100, count)
                    self.assertEqual(totals[names[side]], (elements, len(want)))
                    self.assertEqual(selected[names[side]], want)
                self.assertEqual(sdps, want_sdps)
                self.assertIn('PR: ' + ('YES' if want_sdps else 'NO'), lines)

    def test_greenacre_adjustment_modes(self):
        # -G published evaluates 1/Q as a real number (Rausell et al. 2010, SI B.2); legacy, the default,
        # keeps the original integer 1/Q = 0. Prediction from the legacy run alone: an axis's adjusted
        # inertia is its mean squared coordinate, so lambda = (Q-1)/Q * sqrt(mean square), and published
        # coordinates are legacy coordinates scaled by (lambda - 1/Q) / lambda.
        sequences = self.unequal_groups()            # 160 columns, so 1/Q matters for weak axes
        runs = {}
        for mode, options in [('default', ()), ('legacy', ('-G', 'legacy')), ('published', ('-G', 'published'))]:
            result = self.engine(sequences, '-v', '-x', '3', *options)
            self.assertEqual(result.returncode, 0, result.stdout[-2000:])
            report = (self.directory / 'probe.s3').read_text()
            self.assertIn('UI: Greenacre adjustment: ' + ('published' if mode == 'published' else 'legacy'), report)
            runs[mode] = {line.split('\t')[1]: [float(v) for v in line.split('\t')[2:]]
                          for line in report.splitlines() if line.startswith('SeqCoord:')}
        self.assertEqual(runs['default'], runs['legacy'])
        seqs = [seq for _, seq in sequences]
        N, Q = len(seqs), len(seqs[0])
        J = sum(len({s[p] for s in seqs}) for p in range(Q))
        legacy = runs['legacy']
        K = len(next(iter(legacy.values())))
        lam = [(Q - 1) / Q * (sum(c[j] ** 2 for c in legacy.values()) / N) ** 0.5 for j in range(K)]
        self.assertAlmostEqual(sum(lam), (J - Q) / Q, places=4)  # all axes recovered
        for name, coords in legacy.items():
            for j in range(K):
                expected = coords[j] * (lam[j] - 1 / Q) / lam[j]
                self.assertAlmostEqual(runs['published'][name][j], expected,
                                       delta=1e-4 * abs(expected) + 1e-9)
        self.assertLess((lam[-1] - 1 / Q) / lam[-1], 0.7)    # the weakest axis shrinks substantially
        result = self.engine(sequences, '-G', 'bogus')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('requires legacy, published or reference', result.stdout)

    def test_greenacre_reference_mode(self):
        # -G reference implements the retention and inertia normalization of mjca (R package ca, lambda =
        # "adjusted") while keeping S3det's coordinate scaling: axes with lambda >= 1/Q, shares of the adjusted
        # total inertia (Q/(Q-1)) * (sum of lambda^2 - (J-Q)/Q^2) over all axes. Oracle: lambda is recovered from the legacy run's coordinates (as above), and the sum
        # of lambda^2 comes directly from the alignment as ||X||^2 - 1, where X (samples x samples) has
        # entries (1/Q) * sum over positions sharing a state of 1/(count of that state); its eigenvalues are
        # 1 (trivial) and the lambdas.
        small = ['KKKKVVVVVVVV', 'KKKKKKKKVVVV', 'KVKVKVKVKVKK', 'KKVVKKVVKVVV']  # lambda .42 .26 .21 .12, 1/Q = .25
        cases = {'nine samples, 160 columns': self.unequal_groups(),
                 'more samples than indicator columns': [(f's{i}', ''.join(c[i] for c in small)) for i in range(12)]}
        for label, sequences in cases.items():
            with self.subTest(label):
                seqs = [seq for _, seq in sequences]
                N, Q = len(seqs), len(seqs[0])
                counts = [{} for _ in range(Q)]
                for s in seqs:
                    for p, state in enumerate(s):
                        counts[p][state] = counts[p].get(state, 0) + 1
                J = sum(len(c) for c in counts)
                X = [[sum(1 / counts[p][a[p]] for p in range(Q) if a[p] == b[p]) / Q for b in seqs] for a in seqs]
                sum_squares = sum(x * x for row in X for x in row) - 1
                total = Q / (Q - 1) * (sum_squares - (J - Q) / Q ** 2)

                result = self.engine(sequences, '-v', '-x', '1', '-s', '0', '-G', 'legacy')
                self.assertEqual(result.returncode, 0, result.stdout[-2000:])
                legacy = {line.split('\t')[1]: [float(v) for v in line.split('\t')[2:]]
                          for line in (self.directory / 'probe.s3').read_text().splitlines() if line.startswith('SeqCoord:')}
                K = len(next(iter(legacy.values())))
                lam = [(Q - 1) / Q * (sum(c[j] ** 2 for c in legacy.values()) / N) ** 0.5 for j in range(K)]
                self.assertAlmostEqual(sum(l * l for l in lam), sum_squares, delta=1e-5 * sum_squares)  # all axes

                kept = sum(l >= 1 / Q for l in lam)
                selected = min(3, kept)
                result = self.engine(sequences, '-v', '-x', str(selected), '-s', '0', '-G', 'reference')
                self.assertEqual(result.returncode, 0, result.stdout[-2000:])
                report = (self.directory / 'probe.s3').read_text()
                self.assertIn('UI: Greenacre adjustment: reference', report)
                self.assertNotIn('Warning', report)
                reported_total = float(re.search(r'UI: Adjusted total inertia: (\S+)', report).group(1))
                self.assertAlmostEqual(reported_total, total, delta=1e-8 * total)
                reference = {line.split('\t')[1]: [float(v) for v in line.split('\t')[2:]]
                             for line in report.splitlines() if line.startswith('SeqCoord:')}
                for name, coords in legacy.items():        # kept axes scaled as published; others dropped
                    self.assertEqual(len(reference[name]), kept)
                    for j in range(kept):
                        expected = coords[j] * (lam[j] - 1 / Q) / lam[j]
                        self.assertAlmostEqual(reference[name][j], expected, delta=1e-4 * abs(expected) + 1e-9)
                shares = [100 * (Q / (Q - 1)) ** 2 * (l - 1 / Q) ** 2 / total for l in lam[:kept]]
                self.assertLessEqual(sum(shares), 100)
                for axis in range(1, selected + 1):
                    printed = float(re.search(rf'UI: Percentage of variance explained by the axis {axis}  '
                                              r'\(selected\): (\S+) %', report).group(1))
                    self.assertAlmostEqual(printed, shares[axis - 1], delta=1e-4 * shares[axis - 1])
                if label.startswith('more'):
                    self.assertEqual((K, kept), (4, 2))   # published retention (lambda >= 1/Q^2) keeps all four

    def test_engine_runs_from_any_directory_and_read_only_install(self):
        # conf.h and the R script are found beside the executable, also through a symbolic link;
        # the indicator dump goes next to the output, so the installation can be read-only.
        source = Path(os.environ['CHROMDET_ENGINE'])
        install = self.directory / 'install'
        install.mkdir()
        for name in ('S3det_v2.4.exe', 'conf.h', 'S3det_Wilcoxon_test.R'):
            shutil.copy2(source / name, install / name)
        links = self.directory / 'bin'
        links.mkdir()
        (links / 'S3det_v2.4.exe').symlink_to(install / 'S3det_v2.4.exe')
        work = self.directory / 'work'
        work.mkdir()
        fasta = self.write_unequal_groups(work / 'probe.fa')
        install.chmod(0o555)
        self.addCleanup(install.chmod, 0o755)
        for executable in (install / 'S3det_v2.4.exe', links / 'S3det_v2.4.exe'):
            with self.subTest(executable.parent.name):
                out = work / f'{executable.parent.name}.s3'
                result = run(executable, '-i', fasta, '-o', out, '-v', cwd=work)   # automatic axes: runs R
                self.assertEqual(result.returncode, 0, result.stdout[-2000:])
                self.assertGreater(Path(f'{out}.disjunctive.txt').stat().st_size, 0)
        self.assertEqual(sorted(p.name for p in install.iterdir()),
                         ['S3det_Wilcoxon_test.R', 'S3det_v2.4.exe', 'conf.h'])
        self.assertFalse((work / 'disjunctive.txt').exists())

    def test_concurrent_engine_runs_keep_separate_dumps(self):
        # Runs sharing a working directory used to write the same disjunctive.txt.
        fasta = self.write_unequal_groups(self.directory / 'probe.fa')
        engine = Path(os.environ['CHROMDET_ENGINE']) / 'S3det_v2.4.exe'
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(lambda k: run(engine, '-i', fasta, '-o', self.directory / f'run{k}.s3',
                                                  '-v', cwd=self.directory), range(4)))
        for result in results:
            self.assertEqual(result.returncode, 0, result.stdout[-2000:])
        dumps = [(self.directory / f'run{k}.s3.disjunctive.txt').read_bytes() for k in range(4)]
        self.assertGreater(len(dumps[0]), 0)
        self.assertTrue(all(dump == dumps[0] for dump in dumps))
        self.assertFalse((self.directory / 'disjunctive.txt').exists())

    def test_tmpdir_takes_precedence_over_conf(self):
        # Automatic axis selection runs the Wilcoxon step, which creates its workspace in TMPDIR.
        sequences = self.unequal_groups()
        scratch = self.directory / 'tmp'
        scratch.mkdir()
        result = self.engine(sequences, env=dict(os.environ, TMPDIR=str(scratch)))
        self.assertEqual(result.returncode, 0, result.stdout)
        # The engine's workspace was created there and removed (R may keep its own Rtmp folder).
        self.assertEqual(list(scratch.glob('chromdet-wilcoxon-*')), [])
        missing = self.directory / 'no such directory'
        result = self.engine(sequences, env=dict(os.environ, TMPDIR=str(missing)))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(f'cannot create a temporary directory in {missing}', result.stdout)

    def test_too_few_axes_stop_with_guidance(self):
        # H1/H2: identical 3-way (2 axes) or 2-way (1 axis) partitions in every column used to
        # end in a silent zero-axis selection or a misleading R error.
        three = [(f's{i}', ''.join('KVg'[(i // 3 + p) % 3] for p in range(40))) for i in range(9)]
        two = [(f's{i}', ''.join('KV'[(i // 3 + p) % 2] for p in range(40))) for i in range(6)]
        for name, sequences in [('two axes', three), ('one axis', two)]:
            with self.subTest(name):
                result = self.engine(sequences)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn('-x N', result.stdout)
                self.assertNotIn('S3det_Wilcoxon_test.R', result.stdout)
        # The suggested remedy works: a fixed axis count recovers the three planted groups.
        result = self.engine(three, '-x', '2')
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn('Number of groups selected: 3', result.stdout)

    @staticmethod
    def unequal_groups():
        # Nine samples in three groups: A splits from B+C twice as often as C from A+B; a quarter
        # of the columns are noise, so more than two axes are available.
        rng = random.Random(7)
        columns = []
        for p in range(160):
            if p % 4 in (0, 1):
                columns.append('KKKVVVVVV')
            elif p % 4 == 2:
                columns.append('KKKKKKVVV')
            else:
                columns.append(''.join(rng.choice('KV') for _ in range(9)))
        return [(f's{i}', ''.join(c[i] for c in columns)) for i in range(9)]

    def assertPerAxis(self, values, total=None):
        self.assertGreaterEqual(len(values), 3, values)
        for earlier, later in zip(values, values[1:]):
            self.assertGreaterEqual(earlier + 1e-4, later, values)    # never a running sum
        if total is not None:
            self.assertAlmostEqual(sum(values), total, delta=0.001 * len(values), msg=values)

    def test_variance_lines_are_per_axis(self):
        sequences = self.unequal_groups()
        result = self.engine(sequences, '-x', '3')                     # unsupervised branch
        self.assertEqual(result.returncode, 0, result.stdout)
        report = (self.directory / 'probe.s3').read_text()
        values = [float(v) for v in re.findall(r'^UI: Percentage of variance explained by the axis \d+  '
                                               r'\(selected\): (\S+) %', report, re.M)]
        total = float(re.search(r'^UI: Percentage of initial variance considered informative: (\S+) %',
                                report, re.M).group(1))
        self.assertPerAxis(values, total)
        self.assertLess(total, 100)
        # Supervised branch: fewer than ten axes are available here, which the listing used to overrun.
        groups = self.directory / 'groups.func'
        groups.write_text('A\tB\tC\n' + ''.join(
            f'{name}\t' + '\t'.join('1' if i // 3 == g else '0' for g in range(3)) + '\n'
            for i, (name, _) in enumerate(sequences)))
        result = self.engine(sequences, '-f', groups)
        self.assertEqual(result.returncode, 0, result.stdout)
        listed = [float(v) for v in re.findall(r'Percentage of variance explained by the axis \d+  '
                                               r'\((?:not )?selected\): (\S+) %', result.stdout)]
        self.assertPerAxis(listed)
        self.assertAlmostEqual(sum(listed), 100, delta=0.001 * len(listed))

    def test_engine_outlier_removal_stops_the_interface(self):
        # H3 with the real engine: one sample shares no state with any other sample.
        rng = random.Random(3)
        names = [f's{i}' for i in range(6)] + ['odd']
        seqs = {n: ''.join(('K' if (i < 3) == (p % 2 == 0) else 'V') if p % 5 else rng.choice('KV')
                           for p in range(200)) for i, n in enumerate(names[:6])}
        seqs['odd'] = ''.join(rng.choice('gij') for _ in range(200))
        (self.directory / 'x.fa').write_text(''.join(f'>{n}\n{seqs[n]}\n' for n in names))
        header = '|'.join(names)
        (self.directory / 'x.tab').write_text(f'#Chr\tStart\tEnd\t{header}\t{header}\n' + ''.join(
            f'chr1\t{p * 200}\t{p * 200 + 200}\t' + '|'.join(seqs[n][p] for n in names) + '\t1\n'
            for p in range(200)))
        result = run('perl', ROOT / 'scripts/S3det_interface.pl', '-d', self.directory,
                     '-s', os.environ['CHROMDET_ENGINE'], '-f', 'x.fa', '-x', 'x.tab')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('odd', result.stderr)
        self.assertEqual(list(self.directory.glob('*.tsv')), [])


if __name__ == '__main__':
    unittest.main()

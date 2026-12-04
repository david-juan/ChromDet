"""Manufactured fixtures for half-open intervals, sample identity and tool failures.

Run: python3 -m unittest discover -s tests -v
CHROMDET_ROOT may select a disposable baseline checkout for negative controls.
"""
import concurrent.futures
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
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
        exe.write_text('#!/usr/bin/perl\nopen my $f, ">", "called"; print $f "yes"; exit 9;\n')
        exe.chmod(0o755)
        result = self.prepare([('chr1', 0, 200, 'AABB'), ('chrX', 0, 200, 'ABAB')],
                              master=True, extra=('-s', engine))
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue(sentinel.exists(), result.stderr)
        self.assertEqual([r[0] for r in self.records()], ['chr1', 'chrX'])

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

    def test_cdr_schema_and_sample_reordering(self):
        self.executable('S3det_v2.4.exe', '''#!/usr/bin/perl
my %a = @ARGV; open my $f, '>', $a{'-o'} or die $!;
print $f "UI: Number of axes selected: 1\\nUI: Number of groups selected: 2\\nSeqCoord: s1 0.1\\nSeqCoord: s2 0.2\\nCL: s1 2\\nCL: s2 1\\nRE: 1 x x x 1_vs_2\\n";
''')
        (self.directory / 'input.fa').write_text('>s1\nK\n>s2\nV\n')
        (self.directory / 'input.tab').write_text(
            '#Chr\tStart\tEnd\ts1|s2\ts1|s2\nchr1\t0\t200\tA|B\t1|2\n')
        result = run('perl', ROOT / 'scripts/S3det_interface.pl', '-d', self.directory,
                     '-s', self.directory, '-f', 'input.fa', '-x', 'input.tab')
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = [r.split('\t') for r in (self.directory / 'input_CDRs.tsv').read_text().splitlines()]
        self.assertEqual(rows, [['#Chr', 'Start', 'End', 'ClustersSplit', 's2', 's1'],
                                ['chr1', '0', '200', '1_vs_2', 'B', 'A']])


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
    double *p = NULL; int error = 0;
    Wilcoxon_test(argv[1], Matrix(), argv[2], argv[3], p, 3, error);
    if (error) return 7;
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

    def invoke(self, mode='good'):
        return run(self.binary, self.runner, self.directory, self.directory,
                   env=dict(os.environ, MODE=mode, PARENT_WORK=str(self.directory)))

    def test_concurrent_calls_are_isolated_and_cleaned(self):
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(lambda _: self.invoke(), range(4)))
        for result in results:
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(list(map(float, result.stdout.split())), [0.2, 0.4])
        self.assertEqual(list(self.directory.glob('chromdet-wilcoxon-*')), [])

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


if __name__ == '__main__':
    unittest.main()

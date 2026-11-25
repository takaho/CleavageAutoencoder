import argparse
import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))

import annotator


class AnnotatorTest(unittest.TestCase):
    def test_reverse_complement_sequence_match(self):
        self.assertEqual(annotator.minimum_grna_mismatches("TTTGCTTT", ["AAGC"]), 0)

    def test_run_annotates_multiple_peak_files_with_verbose_output(self):
        with tempfile.TemporaryDirectory() as directory:
            genome_dir = os.path.join(directory, "genome")
            os.mkdir(genome_dir)
            with open(os.path.join(genome_dir, "chr1.fa"), "w") as handle:
                handle.write(">chr1\nTTTTTTACGT\nTTTTTTTTTT\n")
            peaks = os.path.join(directory, "peaks.xls")
            with open(peaks, "w") as handle:
                handle.write(
                    "chr\tstart\tend\tlength\tabs_summit\tpileup\t-log10(pvalue)"
                    "\tfold_enrichment\t-log10(qvalue)\tname\n"
                )
                handle.write("chr1\t6\t9\t4\t7\t1\t5\t1\t2\tpeak1\n")
            peaks_two = os.path.join(directory, "second.tsv")
            with open(peaks_two, "w") as handle:
                handle.write(
                    "chr\tstart\tend\tlength\tabs_summit\tpileup\t-log10(pvalue)"
                    "\tfold_enrichment\t-log10(qvalue)\tname\n"
                )
                handle.write("chr1\t6\t9\t4\t7\t1\t5\t1\t2\tpeak2\n")
            offtargets = os.path.join(directory, "offtargets.tsv")
            with open(offtargets, "w") as handle:
                handle.write("hit\tX\tq\tseq\tchr1\t12\t+\t2\n")
            gtf = os.path.join(directory, "genes.gtf")
            with open(gtf, "w") as handle:
                handle.write('chr1\ttest\texon\t14\t16\t.\t+\t.\tgene_name "GENE"; exon_number 3;\n')
            output_dir = os.path.join(directory, "annotated")
            args = argparse.Namespace(
                peak=[peaks, peaks_two],
                offtarget=offtargets,
                genome_dir=genome_dir,
                gtf=gtf,
                distance=5,
                grna=["ACGT"],
                flen=8,
                output_dir=output_dir,
                verbose=True,
            )

            status = io.StringIO()
            with contextlib.redirect_stderr(status):
                annotator.run(args)

            with open(os.path.join(output_dir, "peaks.annotated.tsv")) as handle:
                row = handle.read().strip()
            self.assertEqual(row, "chr1\t6\t9\t1e-05\t0.01\thit:12:2\t0\tGENE:e3:5")
            with open(os.path.join(output_dir, "second.annotated.tsv")) as handle:
                second_row = handle.read().strip()
            self.assertEqual(second_row, row)
            self.assertIn("loaded 1 peaks", status.getvalue())
            self.assertIn("wrote 1 records", status.getvalue())

    def test_parse_args_accepts_repeated_peak_options(self):
        args = annotator.parse_args(["--peak", "one.xls", "--peak", "two.xls", "three.tsv"])
        self.assertEqual(args.peak, ["one.xls", "two.xls", "three.tsv"])


if __name__ == "__main__":
    unittest.main()

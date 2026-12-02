"""Consolidated real-tool acceptance fixtures (not a biological benchmark)."""
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

from Bio import SeqIO

BIN = Path(__file__).resolve().parents[1] / "bin"
sys.path.insert(0, str(BIN))
TOOLS = ("seqkit", "minimap2", "samtools", "hifiasm", "nucmer", "delta-filter", "show-coords")


@unittest.skipUnless(all(shutil.which(tool) for tool in TOOLS), "Full CLI toolchain required")
class RealFamilyCLITests(unittest.TestCase):
    def setUp(self):
        retained = os.environ.get("DEGAP_VALIDATION_ARTIFACTS")
        if retained:
            Path(retained).mkdir(parents=True, exist_ok=True)
            self.root = Path(tempfile.mkdtemp(prefix=self._testMethodName + "-", dir=retained))
        else:
            tmp = tempfile.TemporaryDirectory()
            self.addCleanup(tmp.cleanup)
            self.root = Path(tmp.name)
        rng = random.Random(3913)
        self.truth = "".join(rng.choices("ACGT", k=60000))
        self.left = self.root / "left.fa"
        self.right = self.root / "right.fa"
        self.left.write_text(">left\n" + self.truth[:20000] + "\n")
        self.right.write_text(">right\n" + self.truth[40000:] + "\n")
        for platform in ("hifi", "ont"):
            (self.root / (platform + ".fa")).write_text("".join(
                f">{platform}{i}\n{self.truth[start:start+20000]}\n"
                for i, start in enumerate(range(0, 40001, 1000))))

        # Explicit synthetic qualities for the synthetic fixture only; production
        # recovery must never fabricate FASTQ scores from a FASTA input.
        with (self.root / "ont.fastq").open("w") as stream:
            for record in SeqIO.parse(self.root / "ont.fa", "fasta"):
                record.letter_annotations["phred_quality"] = [40] * len(record)
                SeqIO.write(record, stream, "fastq")

    def command(self, script, args, log="command.log"):
        path = self.root / log
        with path.open("w") as stream:
            result = subprocess.run([sys.executable, str(BIN / script)] + args,
                                    stdout=stream, stderr=subprocess.STDOUT, timeout=300)
        self.assertEqual(result.returncode, 0, path.read_text()[-12000:])

    def gap(self, platforms, level=2):
        out = self.root / "gap"
        args = ["--mode", "gapfiller", "--out", str(out), "--seqleft", str(self.left),
                "--seqright", str(self.right), "--MaximumExtensionRound", "6", "-t", "2", "--remove", str(level)]
        for platform in platforms:
            args += ["--" + platform, str(self.root / (platform + (".fastq" if platform == "ont" else ".fa")))]
        self.command("DEGAP.py", args)
        from FamilyResult import load_result
        result = load_result(out)
        self.assertEqual(result["status"], "closed")
        sequences = list(SeqIO.parse(out / result["final_sequence"], "fasta"))
        self.assertEqual([str(record.seq) for record in sequences], [self.truth])
        return out, args

    def test_gap_cli_hifi_and_resume(self):
        out, args = self.gap(["hifi"])
        self.assertTrue((out / "processed_reads" / "hifi_reads.fa").is_file())
        checkpoint = (out / "families.json").read_bytes()
        stages = {str(p): p.stat().st_mtime_ns for p in out.rglob("stage.json")}
        self.command("DEGAP.py", args + ["--flag", "right"], log="resume.log")
        self.assertEqual((out / "families.json").read_bytes(), checkpoint)
        self.assertEqual({str(p): p.stat().st_mtime_ns for p in out.rglob("stage.json")}, stages)

        # Changing raw input must not return the previous, still-valid publication.
        publication = (out / "family-result.json").read_bytes()
        working = out / "processed_reads" / "hifi_reads.fa"
        working_bytes = working.read_bytes()
        (self.root / "hifi.fa").write_text(">new_unrelated_read\n" + "AGCT" * 5000 + "\n")
        failed = subprocess.run([sys.executable, str(BIN/"DEGAP.py"), *args],
                                capture_output=True, text=True, timeout=300)
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn("Original read inputs", failed.stderr)
        self.assertEqual((out / "family-result.json").read_bytes(), publication)
        self.assertEqual(working.read_bytes(), working_bytes)

    def test_gap_cli_ont(self):
        out, args = self.gap(["ont"], level=3)  # inspect full assembler output
        gfas = list(out.glob("attempts/*/*/assembler/hifiasm/*.p_ctg.gfa"))
        self.assertTrue(gfas, "ONT must actually assemble, not succeed only via fallback")
        self.assertTrue(any(any(line.startswith("S\t") for line in p.read_text().splitlines()) for p in gfas))
        for log in out.glob("attempts/*/*/assembler/hifiasm/hifiasm.stderr.log"):
            self.assertNotIn("[ERROR]", log.read_text())
        self.assertTrue(list(out.glob("attempts/*/*/assembler/ont.extension.fastq")))
        receipts = {str(p):p.stat().st_mtime_ns for p in out.rglob("stage.json")}
        databases = {str(p):p.stat().st_mtime_ns for p in (out/"ont-quality-cache").glob("*.sqlite")}
        self.assertEqual(len(databases),1)
        self.command("DEGAP.py", args+["--resume_auto"], log="resume.log")
        self.assertEqual(receipts,{str(p):p.stat().st_mtime_ns for p in out.rglob("stage.json")})
        self.assertEqual(databases,{str(p):p.stat().st_mtime_ns for p in (out/"ont-quality-cache").glob("*.sqlite")})
        source=self.root/"ont.fastq"
        source.write_text(source.read_text().replace("I"*20000,"H"*20000))
        failed=subprocess.run([sys.executable,str(BIN/"DEGAP.py")]+list(map(str,args)),capture_output=True,text=True)
        self.assertNotEqual(failed.returncode,0)
        self.assertIn("Original read inputs",failed.stderr)


    def test_ont_fasta_cannot_be_published_as_biological_exhaustion(self):
        out=self.root/"fasta-only"
        args=[sys.executable,str(BIN/"DEGAP.py"),"--mode","gapfiller","--out",str(out),
              "--seqleft",str(self.left),"--seqright",str(self.right),"--ont",str(self.root/"ont.fa"),
              "--MaximumExtensionRound","1","-t","2"]
        result=subprocess.run(args,capture_output=True,text=True,timeout=300)
        self.assertNotEqual(result.returncode,0)
        self.assertIn("FASTQ",result.stderr)
        self.assertFalse((out/"family-result.json").exists())
        self.assertFalse(list(out.glob("attempts/*/*/assembler/stage.json")))

    def test_ctglinker_ont_uses_original_fastq(self):
        from FamilyCtgLinker import load_ctg_result
        contigs=self.root/"contigs.fa"
        contigs.write_text(self.left.read_text()+self.right.read_text())
        out=self.root/"ont-ctg"
        self.command("DEGAP.py",["--mode","ctglinker","--out",str(out),"--ctgseq",str(contigs),
                                "--ont",str(self.root/"ont.fastq"),"--MaximumExtensionRound","6","-t","2"])
        result=load_ctg_result(out)
        self.assertEqual(len(result["scaffolds"]),1)
        self.assertEqual(str(SeqIO.read(out/"DG.scaffold.fa","fasta").seq),self.truth)
        self.assertTrue(list(out.rglob("ont.extension.fastq")))
        for log in out.rglob("hifiasm.stderr.log"):
            self.assertNotIn("[ERROR]",log.read_text())

    def test_gap_cli_mixed(self):
        self.gap(["hifi", "ont"])

    def test_ctglinker_cli_preserves_complete_scaffold_and_components(self):
        from FamilyCtgLinker import load_ctg_result
        contigs = self.root / "contigs.fa"
        contigs.write_text(self.left.read_text() + self.right.read_text())
        out = self.root / "ctg"
        self.command("DEGAP.py", ["--mode", "ctglinker", "--out", str(out), "--ctgseq", str(contigs),
                                  "--hifi", str(self.root / "hifi.fa"), "--MaximumExtensionRound", "2", "-t", "2"])
        result = load_ctg_result(out)
        self.assertEqual(len(result["scaffolds"]), 1)
        self.assertEqual(str(SeqIO.read(out / "DG.scaffold.fa", "fasta").seq), self.truth)
        self.assertTrue((out / "ctglinker-family-report.html").is_file())
        self.assertTrue((out / "ctglinker_check.json").is_file())
        self.assertTrue((out / "processed_reads" / "hifi_reads.fa").is_file())

    def test_external_bridge_from_auto_to_integrated_genome(self):
        genome, pool, out = self.root/'genome.fa', self.root/'donors.fa', self.root/'external'
        genome.write_text('>chr1\n'+self.truth[:20000]+'N'*100+self.truth[40000:]+'\n')
        pool.write_text('>unused\n'+self.truth+'\n')
        self.command('AutoGapfiller.py', ['--genome',str(genome),'--hifi',str(self.root/'hifi.fa'),
            '--bridge-contigs',str(pool),'--output',str(out),'-t','2','--remove','1'])
        row=json.loads((out/'03.gap_filling/gap_filling_results.json').read_text())['gaps'][0]
        self.assertEqual((row['filled'],row['rounds'],row['bridge']['source']['id']),(True,0,'unused'))
        self.assertEqual(str(SeqIO.read(out/'04.genome_integration/genome.filled.fasta','fasta').seq),self.truth)
        from FamilyResult import load_result
        job=next(out.glob('03.gap_filling/*.bidirectional'));self.assertEqual(load_result(job)['bridge'],row['bridge'])
        self.assertFalse((job/'attempts').exists())

    def test_auto_cli_single_job_to_integrated_genome(self):
        self.auto_cli("hifi")

    def test_auto_prepared_delivery_and_report_regeneration(self):
        genome = self.root / 'genome.fa'
        genome.write_text('>chr1\n' + self.truth[:20000] + 'N'*20000 + self.truth[40000:] + '\n')
        fasta = self.root / 'hifi.fa'
        parts = self.root / 'parts'
        parts.mkdir()
        chunk = parts / 'part001.fa'
        chunk.write_bytes(fasta.read_bytes())
        out = self.root / 'delivery'
        contents = fasta.read_bytes()
        self.command('AutoGapfiller.py', ['--genome', str(genome), '--prepared-hifi-fasta', str(fasta),
                     '--prepared-hifi-parts', str(parts), '-o', str(out), '-t', '2', '--remove', '1'])
        from FamilyResult import load_result
        job = next(out.glob('03.gap_filling/*.bidirectional'))
        self.assertEqual(load_result(job)['status'], 'closed')
        self.assertFalse((job/'attempts').exists())
        self.assertFalse((out/'01.reads_preprocessor/processed_reads').exists())
        self.assertEqual(str(SeqIO.read(out/'04.genome_integration/genome.filled.fasta', 'fasta').seq), self.truth)
        self.assertEqual(chunk.read_bytes(), contents)
        self.assertEqual(fasta.read_bytes(), contents)
        from AutoGapfillerVisualizer import GapFillingVisualizer
        GapFillingVisualizer(out).generate_report()

    def test_auto_cli_ont_preserves_original_fastq_and_resume(self):
        self.auto_cli("ont")

    def auto_cli(self, platform):
        genome = self.root / "genome.fa"
        genome.write_text(">chr1\n" + self.truth[:20000] + "N" * 20000 + self.truth[40000:] + "\n")
        out = self.root / "auto"
        self.command("AutoGapfiller.py", ["--genome", str(genome), "--"+platform, str(self.root / ("ont.fastq" if platform=="ont" else "hifi.fa")),
                                         "--output", str(out), "-w", "1", "-t", "2",
                                         "--MaximumExtensionRound", "6", "--remove", "3"])
        manifests = list(out.rglob("family-result.json"))
        self.assertEqual(len(manifests), 1)
        final = list(out.rglob("genome.filled.fasta"))
        self.assertEqual(len(final), 1)
        self.assertEqual(str(SeqIO.read(final[0], "fasta").seq), self.truth)
        self.assertTrue((out / "05.visualization" / "Global.report.html").is_file())
        scripts = [path.read_text() for path in out.rglob("*.sh") if "DEGAP.py" in path.read_text()]
        self.assertTrue(scripts)
        self.assertTrue(all("--flag" not in script for script in scripts))
        stages = {str(p): p.stat().st_mtime_ns for p in out.rglob("stage.json")}
        self.command("AutoGapfiller.py", ["--genome", str(genome), "--"+platform, str(self.root / ("ont.fastq" if platform=="ont" else "hifi.fa")),
                                         "--output", str(out), "-w", "1", "-t", "2",
                                         "--MaximumExtensionRound", "6", "--remove", "3"], log="resume.log")
        self.assertEqual(str(SeqIO.read(final[0], "fasta").seq), self.truth)
        self.assertEqual({str(p): p.stat().st_mtime_ns for p in out.rglob("stage.json")}, stages)

        if platform == "hifi":
            before = final[0].stat().st_mtime_ns
            failed = subprocess.run([sys.executable, str(BIN/"AutoGapfiller.py"), "--genome", str(genome),
                                     "--hifi", str(self.root/"hifi.fa"), "--output", str(out), "-w", "1", "-t", "2",
                                     "--MaximumExtensionRound", "0", "--remove", "3"],
                                    capture_output=True, text=True, timeout=300)
            self.assertNotEqual(failed.returncode, 0, failed.stdout[-3500:])
            self.assertIn("Family checkpoint inputs, parameters or schema changed", failed.stdout+failed.stderr)
            self.assertEqual(final[0].stat().st_mtime_ns, before)
            self.assertEqual({str(p): p.stat().st_mtime_ns for p in out.rglob("stage.json")}, stages)

        if platform=="ont":
            self.assertTrue(list(out.rglob("ont.extension.fastq")))
            for log in out.rglob("hifiasm.stderr.log"):
                self.assertNotIn("[ERROR]",log.read_text())

    @unittest.skipUnless(shutil.which("parallel"), "GNU parallel required for telomeric read preprocessing")
    def test_telseeker_ctg_cli_direct_result_and_verified_resume(self):
        import csv
        reads = self.root / "telomeric.fa"
        expected = self.truth[:30000] + "TTAGGG" * 120
        reads.write_text(">telo-A\n" + expected + "\n>telo-B\n" + expected[1000:] + "\n")
        out = self.root / "ctg-tel"
        args = ["--mode", "telseeker_ctg", "--out", str(out), "--ctg", str(self.left), "R",
                "--hifi", str(reads), "--motif", "TTAGGG", "--MaximumExtensionRound", "0", "-t", "2"]
        self.command("DEGAP.py", args)
        with (out / "result" / "status.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["status"], "success")
        self.assertEqual(rows[0]["connection_type"], "direct")
        outputs = list(out.rglob("extended.ctg.fa"))
        self.assertEqual(len(outputs), 1)
        self.assertEqual(str(SeqIO.read(outputs[0], "fasta").seq), expected)
        receipts = {str(p): p.stat().st_mtime_ns for p in out.rglob("receipt.json")}
        self.assertTrue(receipts)
        self.command("DEGAP.py", args + ["--resume_auto"], log="resume.log")
        self.assertEqual({str(p): p.stat().st_mtime_ns for p in out.rglob("receipt.json")}, receipts)

    @unittest.skipUnless(shutil.which("parallel"), "GNU parallel required for telomeric read preprocessing")
    def test_telseeker_ctg_single_target_is_not_independent_corroboration(self):
        import csv
        reads = self.root / "single-telomeric.fa"
        reads.write_text(">one\n" + self.truth[:30000] + "TTAGGG" * 120 + "\n")
        out = self.root / "ctg-single-tel"
        self.command("DEGAP.py", ["--mode", "telseeker_ctg", "--out", str(out),
                     "--ctg", str(self.left), "R", "--hifi", str(reads), "--motif", "TTAGGG",
                     "--MaximumExtensionRound", "0", "-t", "2"])
        with (out / "result" / "status.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(rows[0]["status"], "failed")
        evidence = list(out.glob("telseeker_ctg.jobs/*/direct.check/connection-diagnostics.json"))
        self.assertEqual(len(evidence), 1)
        data = json.loads(evidence[0].read_text())
        self.assertEqual(data["reason"], "insufficient_read_support")
        self.assertEqual(data["distinct_read_ids"], 1)
        self.assertEqual(data["support_count_lower_bound"], 1)

    def test_telomere_public_extension_uses_one_family(self):
        from TelSeekerPart2 import TelomereExtender
        from FamilyTelomere import load_telomere_result
        work = self.root / "tel"
        work.mkdir()
        shutil.copyfile(self.left, work / "seed.fa")
        # Two distinct synthetic target reads corroborate the same connection.
        (work / "telo.reads.fa").write_text(
            ">right-A\n" + self.truth[40000:] + "\n>right-B\n" + self.truth[41000:] + "\n")
        processed = work / "processed_reads"
        processed.mkdir()
        reads = processed / "hifi_reads.fa"
        shutil.copyfile(self.root / "hifi.fa", reads)
        index = SeqIO.index_db(str(work / "hifi_reads.idx"), [str(reads)], "fasta")
        index.close()
        (work / "HiFi.reads.stat").write_text("SeedLength 15000\nMaxLength 20000\n")
        item = TelomereExtender("chr.R", work, work, 4, 41, 2, 500,
                                max_rounds=4, max_extension_length=100000, original_hifi=str(reads))
        result = item.run_extension()
        self.assertTrue(result["success"])
        self.assertEqual(str(SeqIO.read(result["connection_info"]["linker_file"], "fasta").seq), self.truth)
        manifest = load_telomere_result(work / "extension")
        self.assertEqual(manifest["result"], result)
        checkpoint = json.loads((work / "extension" / "families.json").read_text())
        self.assertEqual(len(checkpoint["families"]), 1)
        self.assertGreaterEqual(result["connection_info"]["support_count_lower_bound"], 2)
        self.assertTrue(any(r.get("target_search") for r in manifest["rounds"]))


if __name__ == "__main__":
    unittest.main()

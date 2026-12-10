/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import org.jlinalg.sequence.FastqIO;

/** P001: remove rRNA alignments, then retain unique forward alignments in the best mismatch stratum. */
final class Bowtie1RiboAlign {
    private Bowtie1RiboAlign() {}
    static final String HELP = """
        bowtie1 ribo-align --reads POSTTRIM.fastq[.gz] --rrna-index PREFIX --transcript-index PREFIX
            --rrna-mismatches 0..3 [--threads N --bin-dir DIR --timeout-seconds N] [--bam] --out NEW
        Supply single-end, four-line Phred+33 FASTQ after adapter and 5-prime trimming. Use the
        same transcript IDs as the downstream CDS annotation. The depletion mismatch limit is
        explicit because P001 reports only its transcript alignment flags. The second pass uses
        Bowtie 1.3.1 -y -a -m 1 -v 2 --norc --best --strata. Each pass writes a separate bundle.
        Read read-accounting.tsv and footprint-lengths.tsv. --bam also writes transcriptome.bam
        for ribowaltz profile --bams. See docs/literature/bowtie1/RIBO-ALIGN.md.
        """;
    private static final Set<String> OPTIONS = Set.of("reads", "rrna-index", "transcript-index", "rrna-mismatches",
            "threads", "bin-dir", "timeout-seconds", "out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Bowtie1Cli.help(args[0])) { out.print(HELP); return 0; }
        try {
            var rest = new ArrayList<String>();
            boolean bam = false;
            for (var arg : args) {
                if (arg.equals("--bam")) {
                    if (bam) throw new IllegalArgumentException("Duplicate --bam");
                    bam = true;
                } else rest.add(arg);
            }
            var opts = FollowupSupport.options(rest.toArray(String[]::new), OPTIONS);
            boolean wantBam = bam;
            return VariantScoreAnalysis.execute("bowtie1", "ribo-align", opts, out, err,
                    (dir, meta, warnings) -> calculate(opts, wantBam, dir, meta, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bowtie1 ribo-align --help.");
            return 2;
        }
    }

    private static void calculate(Map<String,String> opts, boolean bam, Path dir, Map<String,Object> meta,
                                  List<String> warnings) throws IOException {
        String rrna = FollowupSupport.required(opts, "rrna-index");
        String transcripts = FollowupSupport.required(opts, "transcript-index");
        FollowupSupport.required(opts, "rrna-mismatches");
        int mismatch = FollowupSupport.integer(opts, "rrna-mismatches", 0, 0, 3);
        Path reads = Path.of(FollowupSupport.required(opts, "reads")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(reads)) throw new VariantScoreAnalysis.Unavailable("Supply the trimmed FASTQ at " + reads);
        String hash = FollowupSupport.hash(reads);
        long input = FastqIO.inspect(reads, null).read1().reads();
        Path first = dir.resolve("rrna"), second = dir.resolve("transcript");
        var one = alignArgs(opts, rrna, reads, first);
        one.addAll(List.of("--mismatches", Integer.toString(mismatch), "--report", "1", "--unaligned", "--no-unaligned-sam"));
        var depletion = runPass("rRNA depletion", one, first, warnings);
        Path retained = first.resolve("unaligned.fastq");
        long remaining = FastqIO.inspect(retained, null).read1().reads();
        if (depletion.processed() != input || depletion.unaligned() != remaining || depletion.suppressed() != 0
                || depletion.reportedTemplates() != depletion.reportedAlignments())
            throw new IOException("rRNA pass disagrees with the input or retained FASTQ counts");

        var two = alignArgs(opts, transcripts, retained, second);
        two.addAll(List.of("--mismatches","2","--report","all","--suppress-over","1","--best","--strata",
                "--try-hard","--strand","forward","--unaligned","--suppressed","--no-unaligned-sam"));
        var alignment = runPass("transcript alignment", two, second, warnings);
        long unaligned = FastqIO.inspect(second.resolve("unaligned.fastq"), null).read1().reads();
        long multiple = FastqIO.inspect(second.resolve("suppressed.fastq"), null).read1().reads();
        var lengths = readAlignments(second.resolve("alignments.sam"), bam ? dir.resolve("transcriptome.bam") : null);
        long unique = lengths.values().stream().mapToLong(Long::longValue).sum();
        if (alignment.processed() != remaining || unaligned != alignment.unaligned() || multiple != alignment.suppressed()
                || unique != alignment.reportedTemplates() || unique != alignment.reportedAlignments()
                || Math.addExact(Math.addExact(unique, multiple), unaligned) != remaining)
            throw new IOException("Transcript SAM, side FASTQs and source counts disagree");
        if (!hash.equals(FollowupSupport.hash(reads))) throw new IOException("Trimmed FASTQ changed during alignment");
        try (var table = VariantScoreAnalysis.output(dir, "read-accounting.tsv", "input_reads", "rrna_aligned",
                "after_rrna", "transcript_unique_best", "transcript_multiple_best", "transcript_unaligned")) {
            table.printRecord(input, depletion.aligned(), remaining, unique, multiple, unaligned);
        }
        try (var table = VariantScoreAnalysis.output(dir, "footprint-lengths.tsv", "length_nt", "unique_alignments")) {
            for (var entry : lengths.entrySet()) table.printRecord(entry.getKey(), entry.getValue());
        }
        meta.put("source_version", "Bowtie 1.3.1");
        meta.put("input_fastq_sha256", hash);
        meta.put("rrna_mismatches", mismatch);
        meta.put("rrna_options", List.of("-v", Integer.toString(mismatch), "-k", "1"));
        meta.put("transcript_options", List.of("-y", "-a", "-m", "1", "-v", "2", "--norc", "--best", "--strata"));
        meta.put("stage_manifests", List.of("rrna/manifest.yaml", "transcript/manifest.yaml"));
        meta.put("transcriptome_bam_requested", bam);
        if (remaining == 0) warnings.add("No reads remained after rRNA depletion. Check the input library and rRNA index before interpretation.");
        else if (unique == 0) warnings.add("No unique transcript alignments in the best stratum. Check the FASTQ orientation and transcript reference, then inspect read-accounting.tsv.");
    }

    private static List<String> alignArgs(Map<String,String> opts, String index, Path reads, Path out) {
        var args = new ArrayList<>(List.of("--index", Path.of(index).toAbsolutePath().normalize().toString(),
                "--reads", reads.toString(), "--format", "fastq", "--out", out.toString()));
        for (var name : List.of("threads","bin-dir","timeout-seconds"))
            if (opts.containsKey(name)) args.addAll(List.of("--" + name, opts.get(name)));
        return args;
    }

    private static Counts runPass(String stage, List<String> args, Path out, List<String> warnings) throws IOException {
        var log = new ByteArrayOutputStream();
        int code;
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            code = Bowtie1Original.run("align-original", args.toArray(String[]::new), stream, stream);
        }
        if (code != 0) {
            String message = stage + " failed. " + log.toString(StandardCharsets.UTF_8).strip();
            if (code == 3) throw new VariantScoreAnalysis.Unavailable(message);
            throw new IOException(message);
        }
        if (Files.isRegularFile(out.resolve("WARNINGS.md")))
            warnings.add(stage + " warnings are recorded in " + out.getFileName() + "/WARNINGS.md");
        return Counts.read(out.resolve("summary.tsv"));
    }

    private record Counts(long processed, long aligned, long unaligned, long suppressed, long reportedTemplates,
                          long reportedAlignments) {
        static Counts read(Path file) throws IOException {
            var lines = Files.readAllLines(file);
            if (lines.size() != 2 || !lines.get(0).equals("processed\taligned\tunaligned\tsuppressed\treported_templates\treported_alignments"))
                throw new IOException("Unexpected Bowtie source summary in " + file.getFileName());
            String[] fields = lines.get(1).split("\t", -1);
            if (fields.length != 6) throw new IOException("Incomplete Bowtie source summary");
            long[] v = new long[6];
            for (int i = 0; i < v.length; i++) {
                v[i] = Long.parseLong(fields[i]);
                if (v[i] < 0) throw new IOException("Negative Bowtie source count");
            }
            if (Math.addExact(v[1],v[2]) != v[0] || Math.addExact(v[3],v[4]) != v[1])
                throw new IOException("Bowtie source summary does not conserve templates");
            return new Counts(v[0],v[1],v[2],v[3],v[4],v[5]);
        }
    }

    static Map<Integer,Long> readAlignments(Path sam, Path bam) throws IOException {
        var lengths = new TreeMap<Integer,Long>();
        try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(sam);
             SAMFileWriter writer = bam == null ? null : new SAMFileWriterFactory()
                     .makeBAMWriter(reader.getFileHeader(), true, bam.toFile())) {
            for (var r : reader) {
                int length = r.getReadLength();
                if (r.getFlags() != 0 || length < 1 || r.getAlignmentStart() < 1
                        || !r.getCigarString().equals(length + "M"))
                    throw new IOException("Unexpected alignment in the unique forward-only transcript SAM at " + r.getReadName());
                lengths.merge(length, 1L, Math::addExact);
                if (writer != null) writer.addAlignment(r);
            }
        }
        return lengths;
    }
}

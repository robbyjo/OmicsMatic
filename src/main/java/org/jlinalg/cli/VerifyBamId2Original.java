/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class VerifyBamId2Original {
    private VerifyBamId2Original() {}
    private static final String SETUP = "Install the original 2.0.1 executable using tools/literature/verifybamid2_original_install.py "
            + "and pass --executable PATH or set VERIFYBAMID2_EXECUTABLE.";
    static final String HELP = """
        verifybamid2 estimate-original (--bam SAMPLE.bam|SAMPLE.cram | --pileup SAMPLE.Pileup)
          --reference GENOME.fa --svd-prefix PANEL_PREFIX --out NEW [--executable PATH]
          [--runtime-version 2.0.1] [--num-pc 2] [--threads 4] [--seed 12345]
          [--within-ancestry true|false] [--fix-pc PC1:PC2:...] [--fix-alpha FRACTION]
          [--output-pileup true|false] [--disable-sanity-check true|false] [--timeout-seconds 86400]
          Supply a matched reference with its .fai, aligned BAM/CRAM with an adjacent index,
          and a row-matched panel (.bed, .UD, .mu). Pileup accepts stock .Pileup notation.
          The fitted result.selfSM contains raw FREEMIX; result.Ancestry contains fitted PCs.
          Optional result.Pileup records actual observations. Missing inputs or runtime return
          SKIP3. Invalid inputs, insufficient coverage and runtime failures return FAIL2.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Set.of("--help", "help", "-h").contains(args[1])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("bam", "pileup", "reference", "svd-prefix", "out", "executable", "runtime-version",
                           "num-pc", "threads", "seed", "within-ancestry", "fix-pc", "fix-alpha",
                           "output-pileup", "disable-sanity-check", "timeout-seconds"));
            return VariantScoreAnalysis.execute("verifybamid2", "estimate-original", options, out, err,
                    (work, manifest, warnings) -> estimate(options, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage());
            return 2;
        }
    }

    private static Path regular(Path path, String action) throws IOException {
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing " + path + ". " + action);
        return path;
    }

    private static Path path(Map<String,String> opts, String key) {
        return Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
    }

    private static Path index(Path alignment) throws IOException {
        String name = alignment.getFileName().toString();
        String suffix = name.toLowerCase(java.util.Locale.ROOT).endsWith(".cram") ? ".crai" : ".bai";
        Path full = Path.of(alignment + suffix);
        if (Files.isRegularFile(full)) return full;
        int dot = name.lastIndexOf('.');
        if (dot > 0) {
            Path alternate = alignment.resolveSibling(name.substring(0, dot) + suffix);
            if (Files.isRegularFile(alternate)) return alternate;
        }
        return regular(full, "Coordinate-sort the alignment and use samtools index.");
    }

    private static double finite(String raw) {
        double n = Double.parseDouble(raw);
        if (!Double.isFinite(n)) throw new IllegalArgumentException("Expected a finite value: " + raw);
        return n;
    }

    private static long checkPanel(Path prefix, int dims) throws IOException {
        try (var bed = Files.newBufferedReader(Path.of(prefix + ".bed"));
             var ud = Files.newBufferedReader(Path.of(prefix + ".UD"));
             var mu = Files.newBufferedReader(Path.of(prefix + ".mu"))) {
            long row = 0;
            for (String line; (line = bed.readLine()) != null;) {
                ++row;
                String loading = ud.readLine(), mean = mu.readLine();
                if (loading == null || mean == null) throw new IOException("BED, UD and mu row counts differ at " + row);
                String[] locus = line.strip().split("\\s+"), pcs = loading.strip().split("\\s+"), center = mean.strip().split("\\s+");
                if (locus.length != 5 || !locus[3].matches("[ACGT]") || !locus[4].matches("[ACGT]")
                        || locus[3].equals(locus[4]) || Long.parseLong(locus[1]) < 0
                        || Long.parseLong(locus[1]) + 1 != Long.parseLong(locus[2]) || pcs.length < dims || center.length != 2)
                    throw new IOException("Expected matching one-base SNP BED, UD loadings and mu rows at row " + row);
                for (int j = 0; j < dims; j++) finite(pcs[j]);
                finite(center[1]);
            }
            if (row == 0 || ud.readLine() != null || mu.readLine() != null) throw new IOException("Empty or unequal-length panel files");
            return row;
        }
    }

    private static void checkPileup(Path input, List<String> warnings) throws IOException {
        try (var reader = Files.newBufferedReader(input)) {
            long row = 0, extraQualityRows = 0;
            for (String line; (line = reader.readLine()) != null;) {
                row++;
                String[] f = line.split("\t", -1);
                if (f.length != 6 || f[0].isBlank() || Integer.parseInt(f[1]) < 1
                        || !f[2].matches("[ACGTN]") || Integer.parseInt(f[3]) != f[4].length()
                        || !f[4].matches("[ACGTNacgtn.,]+") || f[4].length() > f[5].length()
                        || f[5].chars().anyMatch(c -> c < 33 || c > 126))
                    throw new IOException("Invalid six-column stock .Pileup at row " + row + ". Supply the stock base or reference symbols and sufficient Phred+33 quality characters.");
                if (f[5].length() > f[4].length()) extraQualityRows++;
            }
            if (extraQualityRows > 0) warnings.add(extraQualityRows + " original pileup rows carry extra quality characters. Passing the complete original rows to the stock parser.");
            if (row == 0) throw new IOException("Empty .Pileup. Check marker coverage and alignment/reference chromosome naming.");
        }
    }

    private static void estimate(Map<String,String> o, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        if (!o.getOrDefault("runtime-version", "2.0.1").equals("2.0.1")) throw new IllegalArgumentException("Use --runtime-version 2.0.1");
        boolean bam = o.containsKey("bam");
        if (bam == o.containsKey("pileup")) throw new IllegalArgumentException("Supply exactly one of --bam and --pileup");
        int dims = FollowupSupport.integer(o,"num-pc",2,1,4);
        int threads = FollowupSupport.integer(o,"threads",4,1,Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(o,"seed",12345,0,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(o,"timeout-seconds",86400,1,604800);
        boolean within = FollowupSupport.bool(o,"within-ancestry",false);
        boolean writePileup = FollowupSupport.bool(o,"output-pileup",false);
        boolean skipSanity = FollowupSupport.bool(o,"disable-sanity-check",false);
        if (o.containsKey("fix-pc") && o.containsKey("fix-alpha")) throw new IllegalArgumentException("Choose one of --fix-pc and --fix-alpha");
        if (o.containsKey("fix-pc")) {
            String[] values = o.get("fix-pc").split(":",-1);
            if (values.length != dims) throw new IllegalArgumentException("--fix-pc requires exactly --num-pc colon-separated values");
            for (String value : values) finite(value);
        }
        if (o.containsKey("fix-alpha")) {
            double alpha = finite(o.get("fix-alpha"));
            if (alpha < 0 || alpha > 1) throw new IllegalArgumentException("--fix-alpha must be in [0,1]");
        }
        Path input = regular(path(o,bam ? "bam" : "pileup"),"Restore the input alignment or original pileup.");
        Path reference = regular(path(o,"reference"),"Restore the matching human reference FASTA.");
        Path fai = regular(Path.of(reference + ".fai"),"Index the FASTA with samtools faidx.");
        Path prefix = path(o,"svd-prefix");
        for (String ext : List.of("bed","UD","mu")) regular(Path.of(prefix + "." + ext),"Restore the three matched panel files for this build.");
        Path inputIndex = bam ? index(input) : null;
        if (!bam) checkPileup(input, warnings);
        long markerCount = checkPanel(prefix,dims);
        String exe = o.getOrDefault("executable", System.getenv().getOrDefault("VERIFYBAMID2_EXECUTABLE","VerifyBamID"));
        if (o.containsKey("executable") || !exe.equals("VerifyBamID")) exe = Path.of(exe).toAbsolutePath().normalize().toString();
        Path probe = work.resolve("version.log");
        Biobambam2Original.invoke(List.of(exe,"--help"),null,null,probe,work,30,SETUP);
        try (var lines = Files.lines(probe)) {
            if (lines.noneMatch(l -> l.strip().equals("Version:2.0.1")))
                throw new VariantScoreAnalysis.Unavailable("Expected original VerifyBamID2 2.0.1. " + SETUP);
        }
        var cmd = new ArrayList<>(List.of(exe, bam ? "--BamFile" : "--PileupFile", input.toString(),
                "--Reference",reference.toString(),"--SVDPrefix",prefix.toString(),"--Output","result",
                "--NumPC",Integer.toString(dims),"--NumThread",Integer.toString(threads),"--Seed",Integer.toString(seed)));
        if (within) cmd.add("--WithinAncestry");
        if (writePileup) cmd.add("--OutputPileup");
        if (skipSanity) cmd.add("--DisableSanityCheck");
        if (o.containsKey("fix-pc")) cmd.addAll(List.of("--FixPC",o.get("fix-pc")));
        if (o.containsKey("fix-alpha")) cmd.addAll(List.of("--FixAlpha",o.get("fix-alpha")));
        Path log = work.resolve("upstream.log");
        int status = Biobambam2Original.invoke(cmd,null,null,log,work,timeout,SETUP);
        if (status != 0) throw new IOException("VerifyBamID2 exited " + status + ". " + tail(log)
                + " Check marker coverage, assembly, contig naming, and the alignment index.");
        requireProducts(work, writePileup);
        inspectSelf(work.resolve("result.selfSM"),markerCount,warnings);
        try (BufferedReader in = Files.newBufferedReader(work.resolve("result.Ancestry"))) {
            if (!"PC\tContaminatingSample\tIntendedSample".equals(in.readLine())) throw new IOException("Unexpected original ancestry header");
            for (int i=1;i<=dims;i++) {
                String row=in.readLine(); String[] fields=row == null ? new String[0] : row.split("\t",-1);
                if (fields.length!=3 || !Integer.toString(i).equals(fields[0])) throw new IOException("Missing original ancestry PC " + i);
                if (!Double.isFinite(number(fields[1])) || !Double.isFinite(number(fields[2])))
                    warnings.add("Original ancestry PC " + i + " is nonfinite. Check panel coverage and model identifiability.");
            }
            if (in.readLine()!=null) throw new IOException("Unexpected additional original ancestry rows");
        }
        if (skipSanity) warnings.add("Stock marker sanity checking was disabled explicitly. Check coverage and fit the same sample with sanity checking enabled before applying a QC cutoff.");
        if (!bam) warnings.add("Pileup input lacks alignment metadata. Original #READS is NA; retain the input sample identity separately.");
        manifest.put("upstream_version","2.0.1");
        manifest.put("source_commit","83a1c936ef2e1a8c9e78ed2d2e2d328adf0c6447");
        manifest.put("original_command",cmd);
        manifest.put("panel_markers",markerCount);
        manifest.put(bam ? "alignment_sha256" : "pileup_sha256",FollowupSupport.hash(input));
        manifest.put("reference_sha256",FollowupSupport.hash(reference));
        manifest.put("reference_index_sha256",FollowupSupport.hash(fai));
        if (inputIndex != null) manifest.put("alignment_index_sha256",FollowupSupport.hash(inputIndex));
        for (String ext : List.of("bed","UD","mu")) manifest.put("panel_"+ext+"_sha256",FollowupSupport.hash(Path.of(prefix+"."+ext)));
        if (Files.isRegularFile(Path.of(exe))) manifest.put("executable_sha256",FollowupSupport.hash(Path.of(exe)));
    }

    static void requireProducts(Path work, boolean pileup) throws IOException {
        for (String name : pileup ? List.of("selfSM","Ancestry","Pileup") : List.of("selfSM","Ancestry")) {
            if (!Files.isRegularFile(work.resolve("result." + name)))
                throw new IOException("VerifyBamID2 exited successfully but did not produce result." + name
                        + ". Check the original executable, disk space and write permissions.");
        }
    }

    private static double number(String s) {
        return switch(s.toLowerCase(java.util.Locale.ROOT)) {
            case "na","nan","-nan","inf","+inf","-inf" -> Double.NaN;
            default -> Double.parseDouble(s);
        };
    }

    static void inspectSelf(Path path,long markerCount,List<String> warnings) throws IOException {
        try (var in=Files.newBufferedReader(path)) {
            String header=in.readLine(),line=in.readLine();
            if (header==null || !header.startsWith("#SEQ_ID\tRG\tCHIP_ID\t#SNPS\t#READS\tAVG_DP\tFREEMIX\t")
                    || line==null || in.readLine()!=null) throw new IOException("Expected one original selfSM result row");
            String[] f=line.split("\t",-1);
            if (f.length!=19 || Long.parseLong(f[3])!=markerCount) throw new IOException("Original selfSM panel denominator or column count differs");
            double contamination=number(f[6]);
            if (f[4].equals("0") || !(number(f[5])>0) || !Double.isFinite(contamination))
                warnings.add("Original output reports absent coverage or a nonfinite fit. This sample has no interpretable contamination estimate. Check the panel, sample and reference.");
            else if (contamination<0 || contamination>0.5) throw new IOException("Unexpected original folded FREEMIX outside [0,0.5]");
        }
    }

    private static String tail(Path path) throws IOException {
        var recent=new ArrayDeque<String>();
        try (var in=Files.newBufferedReader(path)) {
            for (String s; (s=in.readLine())!=null;) if (!s.isBlank()) {
                if (recent.size()==6) recent.removeFirst();
                recent.addLast(s.strip());
            }
        }
        return String.join(" ",recent);
    }
}

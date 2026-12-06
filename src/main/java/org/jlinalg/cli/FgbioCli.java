/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.jar.JarFile;

/** Runs the original fgbio stages used for FFPE and duplex consensus sequencing. */
final class FgbioCli {
    private FgbioCli() { }

    private static final String HELP = """
        fgbio STAGE --profile P137|P036 --jar fgbio.jar --out NEW_DIR [--java JAVA] [--heap-mb MB]
          fastq-to-bam --read1 FASTQ --read2 FASTQ --sample NAME --library LIBRARY
               [--read-structure1 RS --read-structure2 RS] [--read3 FASTQ --read-structure3 RS]
          group --input MAPPED.bam
          call-molecular --input GROUPED.bam --min-reads N                (P137)
          zipper --input ALIGNED.sam --unmapped UNMAPPED.bam --reference REF.fa
               [--zip-stage raw|consensus]                                 (P036)
          call-duplex --input PAIRED_GROUPS.bam [--threads N]              (P036)
          filter-consensus --input CONSENSUS.bam --reference REF.fa
          clip --input NAME_SORTED.bam --reference REF.fa                 (P036)
          duplex-metrics --input PAIRED_GROUPS.bam                         (P036)
        fgbio group-native --input TAGGED.sam|bam [--min-map-q 30] [--edits 1] --out NEW_DIR

        Supply the fgbio 1.3.0 JAR for P137 or 2.2.1 for P036. P137 FASTQ layouts and the molecular
        caller's minimum depth are user inputs. The P137 filter uses a two-read minimum. P036 defaults
        to 8M1S142T for both FASTQs. Supply aligned/template- or name-ordered input appropriate to the
        stage. Zipper takes name-matched alignments and their unmapped originals. Alignment, sorting
        between stages, preparation of reference sidecars and external indexing are separate steps.
        BAM stages write output.bam. Grouping also writes family-size-histogram.txt. Duplex QC writes
        metrics.* and uses the original R plotting dependencies. --timeout-seconds N is optional.
        An unavailable input or runtime yields SKIP3. An invalid request or scientific error yields
        FAIL2. Inspect WARNINGS.md and runtime.log, then retry in a fresh directory.
        """;
    private static final Map<String,List<String>> EXTRA = Map.of(
        "fastq-to-bam",List.of("read1","read2","read3","read-structure1","read-structure2","read-structure3","sample","library"),
        "group",List.of("input"), "call-molecular",List.of("input","min-reads"),
        "zipper",List.of("input","unmapped","reference","zip-stage"),
        "call-duplex",List.of("input","threads"), "filter-consensus",List.of("input","reference"),
        "clip",List.of("input","reference"), "duplex-metrics",List.of("input"));
    private static final Map<String,String> TOOL = Map.of("fastq-to-bam","FastqToBam","group","GroupReadsByUmi",
        "call-molecular","CallMolecularConsensusReads","zipper","ZipperBams","call-duplex","CallDuplexConsensusReads",
        "filter-consensus","FilterConsensusReads","clip","ClipBam","duplex-metrics","CollectDuplexSeqMetrics");
    private static final List<String> METRICS = List.of("family_sizes.txt","duplex_family_sizes.txt",
        "umi_counts.txt","duplex_umi_counts.txt","duplex_yield_metrics.txt");
    private static final Map<String,String> RELEASE_HASH = Map.of(
        "P137","f35f0287848516d6ac40eb248cccba9fc39c516aa1cfa05e71a86e67bb3dfd42",
        "P036","bb875e9a9218b841f39bdd007492b56be25b4d112ef7c22311c554b7b60fcd2c");
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("group-native"))
            return FgbioAdjacencyCli.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String op = args[0];
            if (!EXTRA.containsKey(op)) throw new IllegalArgumentException("Unknown fgbio stage " + op);
            var keys = new HashSet<>(EXTRA.get(op));
            keys.addAll(List.of("profile","jar","java","heap-mb","timeout-seconds","out"));
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            int[] exit = {0};
            FollowupSupport.externalTransaction(opts,"fgbio-"+op,(stage,m) -> {
                Path work = Files.createDirectory(stage.resolve("work"));
                try {
                    execute(op,opts,stage,work,m);
                    m.put("analysis_status",Files.exists(stage.resolve("WARNINGS.md")) ? "completed-with-warnings" : "completed");
                } catch (IOException | RuntimeException failure) {
                    boolean skipped = failure instanceof Unavailable;
                    exit[0] = skipped ? 3 : 2;
                    String message = (skipped ? "SKIP3. " : "FAIL2. ") + failure.getMessage() + "\n";
                    String action = skipped ? "Supply readable inputs and the matching fgbio release, then retry in a fresh directory."
                        : "Check the reported stage, read layout, BAM order and settings. See runtime.log when available and retry in a fresh directory.";
                    Files.writeString(stage.resolve("WARNINGS.md"),message+action+"\n");
                    m.put("analysis_status",skipped ? "skipped" : "failed");
                } finally {
                    try (var paths = Files.walk(work)) {
                        for (Path p : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            Path warnings = Path.of(opts.get("out"),"WARNINGS.md");
            if (Files.exists(warnings)) err.print(Files.readString(warnings));
            if (exit[0] == 0) out.println("Wrote fgbio "+op+" results to "+opts.get("out"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See fgbio --help.");
            return 2;
        }
    }

    private static void execute(String op, Map<String,String> o, Path stage, Path work, Map<String,Object> m)
            throws IOException, InterruptedException {
        String profile = FollowupSupport.required(o,"profile");
        if (!RELEASE_HASH.containsKey(profile)) throw new IllegalArgumentException("Use --profile P036 or P137");
        boolean duplex = profile.equals("P036");
        if (duplex && op.equals("call-molecular") || !duplex && Set.of("call-duplex","zipper","clip","duplex-metrics").contains(op))
            throw new IllegalArgumentException(op+" is not an operation in "+profile);
        String version = duplex ? "2.2.1" : "1.3.0";
        Path tmp = Files.createDirectory(work.resolve("tmp"));
        var arguments = arguments(op,duplex,o,work,tmp);
        var inputs = new LinkedHashMap<String,Path>();
        for (String key : List.of("read1","read2","read3","input","reference","unmapped"))
            if (o.containsKey(key)) inputs.put(key,absolute(o,key));
        String download = "https://github.com/fulcrumgenomics/fgbio/releases/download/"+version+"/fgbio-"+version+".jar";
        if (!o.containsKey("jar")) throw new Unavailable("Set --jar to fgbio "+version+". Official release: "+download);
        Path jar = absolute(o,"jar");
        if (!Files.isRegularFile(jar) || !Files.isReadable(jar))
            throw new Unavailable("Cannot read fgbio "+version+" at "+jar+". Official release: "+download);
        inputs.put("jar",jar);
        Map<?,?> initial = m.get("input_sha256") instanceof Map<?,?> prior ? prior : Map.of();
        var hashes = fingerprints(inputs,initial);
        m.put("input_sha256",hashes);
        checkEdition(jar,version);
        m.put("upstream_version",version);
        m.put("official_release_sha256",RELEASE_HASH.get(profile));
        m.put("matches_official_jar",RELEASE_HASH.get(profile).equals(hashes.get("jar")));
        String java = FollowupSupport.executable(o.getOrDefault("java",ProcessHandle.current().info().command()
                .orElse(Path.of(System.getProperty("java.home"),"bin","java").toString())));
        var command = new ArrayList<String>();
        command.add(java);
        if (o.containsKey("heap-mb")) command.add("-Xmx"+positive(o,"heap-mb")+"m");
        command.add("-Djava.io.tmpdir="+tmp);
        command.addAll(List.of("-jar",jar.toString()));
        command.addAll(arguments);
        m.put("command",command);
        int timeout = o.containsKey("timeout-seconds") ? positive(o,"timeout-seconds") : 0;
        runOriginal(op,command,work,stage.resolve("runtime.log"),timeout,m);
        var outputs = audit(op,work,stage,m);
        try {
            if (!hashes.equals(fingerprints(inputs,Map.of())))
                throw new IOException("An input, reference sidecar or upstream JAR changed during fgbio execution");
        } catch (Unavailable disappeared) {
            throw new IOException("An fgbio input became unavailable during execution. "+disappeared.getMessage(),disappeared);
        }
        m.put("inputs_reverified",true);
        var published = new ArrayList<Path>();
        try {
            for (Path file : outputs) published.add(Files.move(file,stage.resolve(file.getFileName())));
        } catch (IOException failed) {
            for (Path file : published) Files.deleteIfExists(file);
            throw failed;
        }
    }

    static Map<String,String> fingerprints(Map<String,Path> inputs, Map<?,?> precomputed) throws IOException {
        var all = new LinkedHashMap<>(inputs);
        if (all.containsKey("reference")) addReferenceSidecars(all);
        var hashes = new LinkedHashMap<String,String>();
        for (var entry : all.entrySet()) {
            if (!Files.isRegularFile(entry.getValue()) || !Files.isReadable(entry.getValue()))
                throw new Unavailable("Cannot read "+entry.getKey()+" "+entry.getValue());
            Object prior = precomputed.get(entry.getKey());
            hashes.put(entry.getKey(),prior instanceof String hash ? hash : FollowupSupport.hash(entry.getValue()));
        }
        return hashes;
    }

    private static Path absolute(Map<String,String> o, String key) {
        return Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
    }

    private static void addReferenceSidecars(Map<String,Path> files) {
        Path ref = files.get("reference");
        String name = ref.getFileName().toString();
        String stem = name.replaceFirst("(?i)(?:\\.fa|\\.fasta|\\.fna)(?:\\.gz)?$","");
        var paths = new LinkedHashSet<>(List.of(Path.of(ref+".fai"),Path.of(ref+".gzi"),
            Path.of(ref+".dict"),ref.resolveSibling(stem+".dict")));
        for (Path p : paths) if (Files.isRegularFile(p)) files.put("sidecar:"+p.getFileName(),p);
    }

    private static void checkEdition(Path jar, String expected) throws IOException {
        try (var archive = new JarFile(jar.toFile())) {
            var manifest = archive.getManifest();
            if (manifest == null) throw new IOException("Missing fgbio release manifest in "+jar);
            var attrs = manifest.getMainAttributes();
            if (!"com.fulcrumgenomics.cmdline.FgBioMain".equals(attrs.getValue("Main-Class"))
                || !"fgbio".equals(attrs.getValue("Implementation-Title"))
                || !expected.equals(attrs.getValue("Implementation-Version")))
                throw new IOException("Expected fgbio "+expected+" but JAR declares "+attrs.getValue("Implementation-Title")+" "+attrs.getValue("Implementation-Version"));
        }
    }

    private static int positive(Map<String,String> o, String key) {
        FollowupSupport.required(o,key);
        return FollowupSupport.integer(o,key,0,1,Integer.MAX_VALUE);
    }

    static List<String> arguments(String op, boolean duplex, Map<String,String> o, Path work, Path tmp) {
        var a = new ArrayList<String>(List.of("--tmp-dir",tmp.toString()));
        if (duplex && !op.equals("duplex-metrics")) a.add("--async-io=true");
        if (duplex && (op.equals("fastq-to-bam") || op.equals("group"))) a.add("--compression=1");
        if (op.equals("zipper")) {
            String stage = o.getOrDefault("zip-stage","consensus");
            if (!Set.of("raw","consensus").contains(stage)) throw new IllegalArgumentException("--zip-stage must be raw or consensus");
            a.add(stage.equals("raw") ? "--compression=0" : "--compression=1");
        }
        a.add(TOOL.get(op));
        a.add("--input");
        if (op.equals("fastq-to-bam")) {
            a.add(absolute(o,"read1").toString());
            a.add(absolute(o,"read2").toString());
            if (duplex && o.containsKey("read3")) throw new IllegalArgumentException("P036 uses two FASTQs");
            if (o.containsKey("read3")) a.add(absolute(o,"read3").toString());
            a.addAll(List.of("--sample",FollowupSupport.required(o,"sample"),"--library",FollowupSupport.required(o,"library"),"--read-structures"));
            for (int i=1; i <= (o.containsKey("read3") ? 3 : 2); i++) {
                String key = "read-structure"+i;
                a.add(duplex && !o.containsKey(key) ? "8M1S142T" : FollowupSupport.required(o,key));
            }
            if (o.containsKey("read-structure3") && !o.containsKey("read3"))
                throw new IllegalArgumentException("--read-structure3 requires --read3");
        } else a.add(absolute(o,"input").toString());
        a.addAll(List.of("--output",work.resolve(op.equals("duplex-metrics") ? "metrics" : "output.bam").toString()));
        switch (op) {
            case "group" -> a.addAll(List.of("--strategy",duplex ? "paired" : "adjacency","--edits","1",
                "--min-map-q",duplex ? "10" : "30","--family-size-histogram",work.resolve("family-size-histogram.txt").toString()));
            case "zipper" -> a.addAll(List.of("--unmapped",absolute(o,"unmapped").toString(),"--ref",absolute(o,"reference").toString(),
                "--tags-to-reverse","Consensus","--tags-to-revcomp","Consensus"));
            case "call-molecular" -> a.addAll(List.of("--min-reads",String.valueOf(positive(o,"min-reads"))));
            case "call-duplex" -> a.addAll(List.of("--error-rate-pre-umi","45","--error-rate-post-umi","40",
                "--min-input-base-quality","20","--min-reads","4","2","2","--max-reads-per-strand","1000000","--threads",
                String.valueOf(o.containsKey("threads") ? positive(o,"threads") : 16)));
            case "filter-consensus" -> {
                a.addAll(List.of("--ref",absolute(o,"reference").toString(),"--min-reads"));
                if (duplex) a.addAll(List.of("4","2","2","--min-mean-base-quality","50","--require-single-strand-agreement","true"));
                else a.add("2");
                a.addAll(List.of("--max-read-error-rate",duplex ? "0.025" : "0.05","--max-base-error-rate",duplex ? "0.05" : "0.1",
                    "--min-base-quality",duplex ? "60" : "30","--max-no-call-fraction","0.2"));
            }
            case "clip" -> a.addAll(List.of("--ref",absolute(o,"reference").toString(),"--clipping-mode","Hard",
                "--clip-overlapping-reads=true","--read-one-five-prime","7","--read-two-five-prime","7","--sort-order","Coordinate"));
            case "duplex-metrics" -> a.add("--duplex-umi-counts");
            default -> { }
        }
        return a;
    }

    private static void runOriginal(String op, List<String> command, Path work, Path log, int timeout, Map<String,Object> m)
            throws IOException, InterruptedException {
        Process child;
        try {
            child = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new Unavailable("Could not start Java at "+command.get(0)+". Supply --java pointing to a compatible JVM. "+e.getMessage());
        }
        try {
            if (timeout == 0) child.waitFor();
            else if (!child.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("Original fgbio exceeded the "+timeout+" second timeout");
            m.put("upstream_exit",child.exitValue());
            if (child.exitValue() != 0) {
                String last = "", reason = "";
                try (var reader = Files.newBufferedReader(log)) {
                    String line;
                    while ((line=reader.readLine()) != null) {
                        if (!line.isBlank()) last=line.strip();
                        if (line.contains("Caused by:") || reason.isEmpty() && (line.contains("Exception:")
                            || line.contains("Error:") || line.contains("ERROR"))) reason=line.strip();
                    }
                }
                throw upstreamFailure(op,child.exitValue(),reason.isEmpty() ? last : reason);
            }
        } finally {
            if (child.isAlive()) {
                var descendants = OwnedProcesses.descendants(child).toList();
                descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().onExit().join();
            }
        }
    }

    static IOException upstreamFailure(String op, int exit, String reason) {
        String message = "Original fgbio exited "+exit+". "+reason;
        if (op.equals("zipper") && reason.contains("Could not find dictionary next to reference file"))
            return new Unavailable(message+" Supply the reference sequence dictionary next to the FASTA, for example: samtools dict -o reference.dict reference.fa");
        return new IOException(message);
    }

    static List<Path> audit(String op, Path work, Path stage, Map<String,Object> m) throws IOException {
        List<Path> files = new ArrayList<>();
        if (op.equals("duplex-metrics")) {
            var rows = new LinkedHashMap<String,Long>();
            for (String suffix : METRICS) {
                Path table = work.resolve("metrics."+suffix);
                rows.put(suffix,dataRows(table));
                files.add(table);
            }
            m.put("metrics_rows",rows);
            Path pdf = work.resolve("metrics.duplex_qc.pdf");
            boolean plotFailed;
            try (var lines = Files.lines(stage.resolve("runtime.log"))) {
                plotFailed = lines.anyMatch(line -> line.contains("Generation of PDF plots failed"));
            }
            if (!plotFailed && validPdf(pdf)) files.add(pdf);
            else Files.writeString(stage.resolve("WARNINGS.md"),"WARNING. Original fgbio wrote its five duplex metrics tables but no complete QC PDF. Check runtime.log and install Rscript, ggplot2 and scales if permitted before rerunning the plotting stage.\n");
        } else {
            Path bam = work.resolve("output.bam");
            if (!Files.isRegularFile(bam)) throw new IOException("Original fgbio returned without output.bam");
            long records = 0, mapped = 0, umi = 0, molecular = 0;
            try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bam);
                 var iterator = reader.iterator()) {
                if (reader.type() != htsjdk.samtools.SamReader.Type.BAM_TYPE)
                    throw new IOException("Original output is not BAM");
                m.put("bam_sort_order",reader.getFileHeader().getSortOrder().name());
                Path index = htsjdk.samtools.SamFiles.findIndex(bam);
                if (index != null) {
                    if (!reader.hasIndex()) throw new IOException("Could not open the original fgbio BAM index");
                    reader.indexing().getIndex();
                    files.add(index);
                    m.put("bam_index",index.getFileName().toString());
                }
                while (iterator.hasNext()) {
                    var record = iterator.next();
                    records++;
                    if (!record.getReadUnmappedFlag()) mapped++;
                    if (record.hasAttribute("RX")) umi++;
                    if (record.hasAttribute("MI")) molecular++;
                }
            }
            m.put("bam_records",records); m.put("mapped_records",mapped);
            m.put("records_with_RX",umi); m.put("records_with_MI",molecular);
            if (records == 0) Files.writeString(stage.resolve("WARNINGS.md"),
                "WARNING. The original fgbio stage produced a valid BAM with zero records. Inspect the stage input, UMI depth and filtering thresholds before downstream use.\n");
            if (op.equals("zipper")) {
                boolean unverifiedOrder;
                try (var lines = Files.lines(stage.resolve("runtime.log"))) {
                    unverifiedOrder = lines.anyMatch(line -> line.contains("does not appear to be queryname sorted or grouped"));
                }
                if (unverifiedOrder) Files.writeString(stage.resolve("WARNINGS.md"),
                    "WARNING. Original ZipperBams could not confirm queryname grouping from an input header. Verify that both inputs contain matching read names in the same order before using the merged tags. See runtime.log.\n",
                    StandardOpenOption.CREATE,StandardOpenOption.APPEND);
            }
            files.add(bam);
            if (op.equals("group")) {
                Path histogram = work.resolve("family-size-histogram.txt");
                m.put("family_histogram_rows",dataRows(histogram));
                files.add(histogram);
            }
        }
        return files;
    }

    private static long dataRows(Path file) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Original fgbio did not write "+file.getFileName());
        try (var in = Files.newBufferedReader(file)) {
            String header = in.readLine();
            if (header == null || !header.contains("\t")) throw new IOException("Invalid fgbio metrics header in "+file.getFileName());
            long rows = 0;
            String line;
            while ((line=in.readLine()) != null) if (!line.isBlank()) rows++;
            return rows;
        }
    }

    private static boolean validPdf(Path p) throws IOException {
        if (!Files.isRegularFile(p) || Files.size(p)<10) return false;
        try (var in = new java.io.RandomAccessFile(p.toFile(),"r")) {
            byte[] head = new byte[5], tail = new byte[(int)Math.min(1024,in.length())];
            in.readFully(head);
            in.seek(in.length()-tail.length);
            in.readFully(tail);
            return new String(head,java.nio.charset.StandardCharsets.US_ASCII).equals("%PDF-")
                && new String(tail,java.nio.charset.StandardCharsets.ISO_8859_1).contains("%%EOF");
        }
    }
}

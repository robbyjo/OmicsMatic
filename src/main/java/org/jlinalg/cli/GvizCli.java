/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class GvizCli {
    private GvizCli() {}
    private static final String HELP = """
        gviz render --tracks TRACKS.tsv --genome hg38 --chrom chr1 --from 100 --to 500 --out NEW
          [--version 1.46.1|1.38.4] [--format pdf|png] [--width INCHES --height INCHES --dpi 120]
          [--profile standard|p227-fusion] [--highlights HIGHLIGHTS.tsv] [--link-threshold 0.177]
          [--gene-labels true|false] [--collapse-transcripts meta|none]
          [--rscript EXE] [--r-library DIR] [--timeout-seconds 3600]
        The ordered track manifest has tab-separated name, kind and file columns. Relative filenames
        resolve against its directory. Use axis (empty file), annotation, gene, gene-gtf, signal,
        points, heatmap, links, p153-links, bigwig or alignments. Interval TSVs use one-based closed
        coordinates. Highlights use chrom, start, end. BAM requires its adjacent BAI.
        In gene TSVs an empty exon or symbol field represents a missing identifier. The text NA is literal.
        Original Gviz renders results/plot.pdf or plot.png, plus tracks.tsv, track-objects.rds
        and run.json. tracks.tsv reports the constructed object's interval count and its locus count.
        Links accept optional strand and strand2 columns together. p153-links uses the authors'
        width/color transformation on supplied predictions and retains raw scores on the first anchor.
        p227-fusion requires gene or gene-gtf then alignments, highlights, and version 1.38.4.
        Missing input or runtime returns SKIP3. For invalid input or render failure inspect WARNINGS.md
        and original.log. Install the requested Gviz version from Bioconductor and point --rscript
        to its Rscript. Scored P153 arcs also require GenomicInteractions 1.36.0.
        """;
    private static final Set<String> OPTIONS = Set.of("tracks","genome","chrom","from","to","out","version",
        "format","width","height","dpi","profile","highlights","link-threshold","gene-labels","collapse-transcripts",
        "rscript","r-library","timeout-seconds");
    private static final String SETUP = "Install the requested original Bioconductor packages, then supply --rscript and, if needed, --r-library.";
    private static final String TRACK_HEADER = "track_index\tname\tkind\tclass\tinput_rows\tchrom_rows\tlocus_rows\tobject_rows\tobject_locus_rows";
    record Settings(String genome, String chrom, int from, int to, String version, String format, String profile,
                    double width, double height, int dpi, double threshold, boolean geneLabels, String collapse) {
        static Settings parse(Map<String,String> opts) throws IOException {
            String profile = opts.getOrDefault("profile","standard");
            if (!Set.of("standard","p227-fusion").contains(profile)) throw new IOException("Choose standard or p227-fusion profile.");
            boolean fusion = profile.equals("p227-fusion");
            if (fusion && (opts.containsKey("gene-labels") || opts.containsKey("collapse-transcripts"))) {
                throw new IOException("Gene label and transcript options apply to the standard profile; p227-fusion selects the paper's settings.");
            }
            boolean geneLabels = FollowupSupport.bool(opts,"gene-labels",false);
            String collapse = opts.getOrDefault("collapse-transcripts","none");
            if (!Set.of("none","meta").contains(collapse)) throw new IOException("Choose --collapse-transcripts meta or none.");
            String version = opts.getOrDefault("version",fusion ? "1.38.4" : "1.46.1");
            if (!Set.of("1.38.4","1.46.1").contains(version)) throw new GvizTracks.Unavailable("Choose Gviz version 1.38.4 or 1.46.1.");
            if (fusion && !version.equals("1.38.4")) throw new IOException("The study fusion profile requires Gviz 1.38.4.");
            String format = opts.getOrDefault("format","pdf");
            if (!Set.of("pdf","png").contains(format)) throw new IOException("Choose --format pdf or png.");
            String genome = identifier(opts,"genome"), chrom = identifier(opts,"chrom");
            int from = GvizTracks.coordinate(FollowupSupport.required(opts,"from"));
            int to = GvizTracks.coordinate(FollowupSupport.required(opts,"to"));
            if (from >= to) throw new IOException("Supply a plot window of at least two ordered bases.");
            double width = decimal(opts,"width",fusion ? 6 : 10);
            double height = decimal(opts,"height",fusion ? 2.5 : 7);
            int dpi = FollowupSupport.integer(opts,"dpi",120,1,10000);
            if (width <= 0 || height <= 0 || format.equals("png") && (width*dpi < 1 || height*dpi < 1
                    || width*dpi*height*dpi > 100_000_000)) throw new IOException("Use positive dimensions and, for PNG, 1 to 100 million pixels.");
            double threshold = decimal(opts,"link-threshold",0.177);
            if (threshold <= 0 || threshold >= 1) throw new IOException("--link-threshold must be strictly between 0 and 1.");
            return new Settings(genome,chrom,from,to,version,format,profile,width,height,dpi,threshold,geneLabels,collapse);
        }

        private static String identifier(Map<String,String> opts,String key) throws IOException {
            String value = FollowupSupport.required(opts,key);
            if (value.isBlank() || value.chars().anyMatch(Character::isISOControl)) throw new IOException("Invalid --"+key);
            return value;
        }

        private static double decimal(Map<String,String> opts,String key,double fallback) throws IOException {
            double value = Double.parseDouble(opts.getOrDefault(key,Double.toString(fallback)));
            if (!Double.isFinite(value)) throw new IOException("Supply a finite --"+key);
            return value;
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        if (!args[0].equals("render")) { err.println("FAIL2. Use gviz render. See gviz --help."); return 2; }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            int[] exit = {2};
            FollowupSupport.externalTransaction(Map.of("out",FollowupSupport.required(opts,"out")),"gviz-render",(dest,manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dest,".gviz-");
                manifest.put("options",opts);
                try {
                    Settings s = Settings.parse(opts);
                    Path tracks = GvizTracks.input(Path.of(FollowupSupport.required(opts,"tracks")));
                    var data = GvizTracks.prepare(tracks,s.chrom,s.from,s.to,work);
                    var hashes = new LinkedHashMap<>(data.hashes());
                    Path highlights = null;
                    if (opts.containsKey("highlights")) {
                        Path source = GvizTracks.input(Path.of(opts.get("highlights")));
                        hashes.put(source,FollowupSupport.hash(source));
                        highlights = work.resolve("highlights.tsv");
                        var highlight = GvizTracks.table("highlights","highlights",source,highlights,s.chrom,s.from,s.to);
                        if (highlight.locusRows() == 0) throw new IOException("No supplied highlight overlaps the plotting window. Check coordinates and chromosome.");
                    }
                    var kinds = data.tracks().stream().map(GvizTracks.Track::kind).toList();
                    if ((opts.containsKey("gene-labels") || opts.containsKey("collapse-transcripts"))
                            && !kinds.contains("gene") && !kinds.contains("gene-gtf")) {
                        throw new IOException("Gene label and transcript options require a gene or gene-gtf track.");
                    }
                    if (s.profile.equals("p227-fusion") && (highlights == null || kinds.size() != 2
                            || !Set.of("gene","gene-gtf").contains(kinds.get(0)) || !kinds.get(1).equals("alignments"))) {
                        throw new IOException("p227-fusion needs a gene or gene-gtf track, then alignments, plus --highlights.");
                    }
                    if (kinds.contains("p153-links") && !s.version.equals("1.46.1")) throw new IOException("p153-links requires Gviz 1.46.1.");
                    if (opts.containsKey("link-threshold") && !kinds.contains("p153-links")) throw new IOException("--link-threshold applies to p153-links.");
                    var savedHashes = new LinkedHashMap<String,String>();
                    hashes.forEach((p,h) -> savedHashes.put(p.toString(),h));
                    manifest.put("input_sha256",savedHashes);
                    Path script = work.resolve("render.R");
                    try (var resource = GvizCli.class.getResourceAsStream("/org/jlinalg/omics/gviz/render.R")) {
                        if (resource == null) throw new IOException("Rebuild the JAR with its Gviz render.R resource.");
                        Files.copy(resource,script);
                    }
                    manifest.put("workflow_sha256",FollowupSupport.hash(script));
                    Path results = work.resolve("results");
                    render(opts,s,data.manifest(),highlights,script,results,dest.resolve("original.log"));
                    verify(results,s,data.tracks(),warnings);
                    RegenieRuntime.verify(hashes);
                    Files.move(results,dest.resolve("results"));
                    exit[0] = 0;
                } catch (GvizTracks.Unavailable missing) {
                    warnings.add("SKIP3. " + missing.getMessage());
                    exit[0] = 3;
                } catch (InterruptedException interrupted) {
                    Thread.currentThread().interrupt();
                    warnings.add("FAIL2. Rendering was interrupted. Retry in a new output directory.");
                } catch (IOException | RuntimeException invalid) {
                    warnings.add("FAIL2. " + invalid.getMessage() + " Inspect the track manifest and original.log, then rerun in a new directory.");
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("analysis_status",exit[0] == 2 ? "failed" : exit[0] == 3 ? "skipped" : warnings.isEmpty() ? "completed" : "completed-with-warnings");
                if (!warnings.isEmpty()) { Files.write(dest.resolve("WARNINGS.md"),warnings); warnings.forEach(err::println); }
            });
            if (exit[0] == 0) out.println("Wrote the Gviz plot and track metadata to " + Path.of(opts.get("out"),"results"));
            return exit[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + " Check gviz render --help and use a new output directory.");
            return 2;
        }
    }

    private static void render(Map<String,String> opts, Settings s, Path tracks, Path highlights,
                               Path script, Path results, Path log) throws IOException, InterruptedException {
        Path installed = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","gviz",s.version,"bin","Rscript");
        String runtime = opts.getOrDefault("rscript",System.getenv().getOrDefault("GVIZ_RSCRIPT",
            Files.isRegularFile(installed) ? installed.toString() : "Rscript"));
        var args = new ArrayList<>(List.of(FollowupSupport.executable(runtime),"--vanilla",script.toString(),
            "--tracks",tracks.toString(),"--out",results.toString(),"--genome",s.genome,"--chrom",s.chrom,
            "--from",Integer.toString(s.from),"--to",Integer.toString(s.to),"--version",s.version,"--format",s.format,
            "--profile",s.profile,"--width",Double.toString(s.width),"--height",Double.toString(s.height),
            "--dpi",Integer.toString(s.dpi),"--link-threshold",Double.toString(s.threshold)));
        if (s.profile.equals("standard")) {
            args.addAll(List.of("--gene-labels",Boolean.toString(s.geneLabels),"--collapse-transcripts",s.collapse));
        }
        if (highlights != null) args.addAll(List.of("--highlights",highlights.toString()));
        var builder = new ProcessBuilder(args).directory(script.getParent().toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        String library = opts.getOrDefault("r-library",System.getenv().getOrDefault("GVIZ_R_LIBRARY",""));
        if (!library.isEmpty()) {
            Path lib = Path.of(library).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new GvizTracks.Unavailable("R library unavailable at " + lib + ". " + SETUP);
            args.addAll(List.of("--r-library",lib.toString()));
            builder.command(args);
        }
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        Process process;
        try { process = builder.start(); }
        catch (IOException unavailable) { throw new GvizTracks.Unavailable("Cannot start " + runtime + ". " + SETUP); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original Gviz exceeded --timeout-seconds; increase the limit if appropriate.");
            if (process.exitValue() == 3) throw new GvizTracks.Unavailable("Original Gviz runtime or a required package is unavailable. " + SETUP + " Inspect original.log.");
            if (process.exitValue() != 0) throw new IOException("Original Gviz returned exit " + process.exitValue() + ".");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }

    static void verify(Path results, Settings s, List<GvizTracks.Track> tracks, List<String> warnings) throws IOException {
        String image = "plot."+s.format;
        var products = Set.of(image,"tracks.tsv","track-objects.rds");
        if (!Files.isDirectory(results,LinkOption.NOFOLLOW_LINKS) || !Files.isRegularFile(results.resolve("run.json"),LinkOption.NOFOLLOW_LINKS)) {
            throw new IOException("Original Gviz did not return its complete results.");
        }
        try (var paths = Files.list(results)) {
            if (paths.count() != products.size()+1) throw new IOException("Unexpected Gviz output file count.");
        }
        var record = RegenieRuntime.object(results.resolve("run.json"));
        if (!s.version.equals(record.get("version")) || !s.profile.equals(record.get("profile")) || !s.format.equals(record.get("format"))
                || !Boolean.valueOf(s.profile.equals("p227-fusion") || s.geneLabels).equals(record.get("gene_labels"))
                || !(s.profile.equals("p227-fusion") ? "meta" : s.collapse).equals(record.get("collapse_transcripts"))
                || !s.genome.equals(record.get("genome")) || !s.chrom.equals(record.get("chrom"))
                || !(record.get("from") instanceof Number from) || from.longValue() != s.from
                || !(record.get("to") instanceof Number to) || to.longValue() != s.to
                || !(record.get("outputs_sha256") instanceof Map<?,?> hashes) || !hashes.keySet().equals(products)
                || !(record.get("warnings") instanceof List<?> notes) || notes.stream().anyMatch(n -> !(n instanceof String))
                || !(notes.isEmpty() ? "completed" : "completed-with-warnings").equals(record.get("status"))) {
            throw new IOException("Incomplete or inconsistent Gviz receipt.");
        }
        for (String product : products) {
            Path path = results.resolve(product);
            if (!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS) || Files.size(path) == 0
                    || !FollowupSupport.hash(path).equals(hashes.get(product))) throw new IOException("Invalid Gviz output " + product);
        }
        var lines = Files.readAllLines(results.resolve("tracks.tsv"));
        if (lines.size() != tracks.size()+1 || !lines.get(0).equals(TRACK_HEADER)) throw new IOException("Returned Gviz track table is incomplete.");
        var classes = Map.of("axis","GenomeAxisTrack","annotation","AnnotationTrack","gene","GeneRegionTrack",
            "gene-gtf","GeneRegionTrack","signal","DataTrack","points","DataTrack","heatmap","DataTrack","bigwig","DataTrack",
            "alignments","AlignmentsTrack");
        for (int i = 0; i < tracks.size(); i++) {
            var t = tracks.get(i);
            String[] fields = lines.get(i+1).split("\t",-1);
            String expectedClass = classes.getOrDefault(t.kind(),"InteractionTrack");
            if (fields.length != 9 || !fields[0].equals(Integer.toString(i+1)) || !fields[1].equals(t.name())
                    || !fields[2].equals(t.kind()) || !(fields[3].equals(expectedClass) || fields[3].equals("Reference"+expectedClass))) {
                throw new IOException("Original Gviz lost track order, name or class.");
            }
            long inputRows = Long.parseLong(fields[4]), chromosomeRows = Long.parseLong(fields[5]);
            long sourceVisible = Long.parseLong(fields[6]), objects = Long.parseLong(fields[7]);
            long objectVisible = Long.parseLong(fields[8]);
            if (inputRows != t.inputRows() || chromosomeRows != t.chromRows() || sourceVisible < 0 || objectVisible < 0
                    || objects < objectVisible || (sourceVisible > 0 && objectVisible == 0)) {
                throw new IOException("Incomplete Gviz track content for " + t.name());
            }
            if (inputRows >= 0) {
                long expectedSize = t.kind().equals("p153-links") ? t.locusRows() : t.chromRows();
                if (sourceVisible != t.locusRows() || objectVisible != sourceVisible || objects != expectedSize) {
                    throw new IOException("Constructed Gviz objects differ from supplied intervals for " + t.name());
                }
            } else if (t.kind().equals("bigwig") && sourceVisible != objectVisible) {
                throw new IOException("Original BigWig data disagree with the plotted Gviz ranges.");
            }
        }
        verifyImage(results.resolve(image),s);
        notes.forEach(n -> warnings.add((String)n));
    }

    private static void verifyImage(Path path, Settings s) throws IOException {
        try (var input = new RandomAccessFile(path.toFile(),"r")) {
            if (input.length() < 40) throw new IOException("Truncated Gviz image.");
            if (s.format.equals("png")) {
                if (input.readLong() != 0x89504e470d0a1a0aL || input.readInt() != 13 || input.readInt() != 0x49484452) {
                    throw new IOException("Gviz output is not a PNG with IHDR.");
                }
                int width = input.readInt(), height = input.readInt();
                if (width <= 0 || height <= 0 || Math.abs(width-s.width*s.dpi) >= 1 || Math.abs(height-s.height*s.dpi) >= 1) {
                    throw new IOException("Gviz PNG dimensions differ from requested device.");
                }
                input.seek(input.length()-12);
                if (input.readInt() != 0 || input.readLong() != 0x49454e44ae426082L) throw new IOException("Incomplete Gviz PNG.");
            } else {
                byte[] prefix = new byte[5];
                input.readFully(prefix);
                int tailLength = (int)Math.min(40,input.length());
                byte[] tail = new byte[tailLength];
                input.seek(input.length()-tailLength);
                input.readFully(tail);
                if (!new String(prefix, StandardCharsets.US_ASCII).equals("%PDF-")
                        || !new String(tail,StandardCharsets.US_ASCII).stripTrailing().endsWith("%%EOF")) throw new IOException("Incomplete Gviz PDF.");
            }
        }
    }
}

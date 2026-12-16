/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Local, single-region METAL interface to the original LocusZoom 1.4 Python/R distribution. */
final class LocusZoomOriginal {
    private LocusZoomOriginal() { }
    static final String HELP = """
            locuszoom plot-original --input METAL.tsv[.gz] --database LOCAL.db --build hg19|hg38
              --region chrN:START-END --lead rsID|chrN:POS --out NEW [--ld PAIRS.tsv[.gz]]
              [--marker-column MarkerName --p-column P-value --p-scale raw|neglog10]
              [--executable /path/to/bin/locuszoom --python /path/to/python2.7 --timeout 600]
            Uses local LocusZoom Standalone 1.4 and its R dependencies. Supply a SQLite database
            matching the input assembly. Coordinates at START and END are excluded by the release.
            LD requires snp1, snp2, dprime and rsquare from a stated population. Without --ld the
            release draws uncolored association points. Outputs include locus.pdf and markers.tsv.
            """;
    private static final Set<String> OPTIONS = Set.of("input","database","build","region","lead",
            "out","ld","marker-column","p-column","p-scale","executable","python","timeout");
    private static final String CHROM = "(?:[1-9]|1[0-9]|2[0-2]|X|Y)";
    private static final Pattern REGION = Pattern.compile("(?:chr)?(" + CHROM + "):([0-9]+)-([0-9]+)");
    private static final Pattern LEAD = Pattern.compile("rs[0-9]+|chr" + CHROM + ":[1-9][0-9]*");
    private static final Pattern MARKER = Pattern.compile("[A-Za-z0-9][A-Za-z0-9_.,:/-]*");
    private record Region(String chrom, int start, int end) {
        static Region parse(String value) {
            var match = REGION.matcher(value);
            if (!match.matches()) throw new IllegalArgumentException("Use chrN:START-END on chromosomes 1–22, X or Y");
            int start = Integer.parseInt(match.group(2)), end = Integer.parseInt(match.group(3));
            if (start < 1 || start >= end) throw new IllegalArgumentException("Region must have positive increasing endpoints");
            return new Region(match.group(1), start, end);
        }
        String number() { return switch (chrom) { case "X" -> "23"; case "Y" -> "24"; default -> chrom; }; }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("locuszoom","plot-original",options,out,err,
                    (work, manifest, warnings) -> plot(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See locuszoom plot-original --help.");
            return 2;
        }
    }

    private static void plot(Map<String,String> o, Path out, Map<String,Object> manifest,
                             List<String> warnings) throws Exception {
        Region region = Region.parse(FollowupSupport.required(o,"region"));
        String lead = FollowupSupport.required(o,"lead"), build = FollowupSupport.required(o,"build");
        if (!LEAD.matcher(lead).matches()) throw new IOException("Supply a lead rsID or chrN:POS");
        if (!Set.of("hg19","hg38").contains(build)) throw new IOException("Select hg19 or hg38 and a matching database");
        if (lead.startsWith("chr")) {
            String[] parts = lead.substring(3).split(":");
            long pos = Long.parseLong(parts[1]);
            if (!parts[0].equals(region.chrom) || pos <= region.start || pos >= region.end)
                throw new IOException("The coordinate lead must be inside the requested region");
        }
        String scale = o.getOrDefault("p-scale","raw");
        if (!Set.of("raw","neglog10").contains(scale)) throw new IOException("--p-scale must be raw or neglog10");
        int timeout = FollowupSupport.integer(o,"timeout",600,1,86400);
        Path input = source(o,"input"), db = source(o,"database");
        try (var in = Files.newInputStream(db)) {
            if (!Arrays.equals(in.readNBytes(16),"SQLite format 3\0".getBytes(StandardCharsets.US_ASCII)))
                throw new IOException("Supply a SQLite 3 database containing the LocusZoom SNP and annotation tables");
        }
        Path wal = Path.of(db + "-wal");
        if (Files.exists(wal) && Files.size(wal)>0) throw new IOException("Provide a checkpointed copy of the SQLite database");
        Path stage = Files.createTempDirectory("omicsmatic-locuszoom-");
        try {
            Path metal = stage.resolve("metal.tsv");
            manifest.put("input_rows", prepareMetal(input, metal, o.getOrDefault("marker-column","MarkerName"),
                    o.getOrDefault("p-column","P-value"),scale));
            Path ld = null;
            if (o.containsKey("ld")) {
                Path originalLd = source(o,"ld");
                ld = stage.resolve("pairs.tsv");
                manifest.put("input_lead_pairs", prepareLd(originalLd, ld, lead));
                manifest.put("ld_sha256", FollowupSupport.hash(originalLd));
            }
            Path launcher = launcher(o);
            List<String> invocation = new ArrayList<>();
            if (o.containsKey("python")) invocation.add(FollowupSupport.executable(o.get("python")));
            invocation.add(launcher.toString());
            Path probe = stage.resolve("version.log");
            int versionCode = process(invocation,List.of("--help"),stage,probe,Math.min(timeout,30));
            if (versionCode != 0 || !Files.readString(probe).contains("LocusZoom 1.4 (05/01/2017)"))
                throw new VariantScoreAnalysis.Unavailable("Configure the original 1.4 launcher, its configuration and Python 2.7");
            var flags = new ArrayList<>(List.of("--metal",metal.toString(),"--db",db.toString(),"--build",build,
                    "--chr",region.chrom,"--start",String.valueOf(region.start),"--end",String.valueOf(region.end),
                    "--refsnp",lead,"--no-date","--no-cleanup"));
            if (ld == null) flags.add("--no-ld"); else flags.addAll(List.of("--ld",ld.toString()));
            if (scale.equals("neglog10")) flags.add("--no-transform");
            Path log = out.resolve("original.log");
            int code = process(invocation,flags,stage,log,timeout);
            String diagnostic = Files.readString(log);
            if (code != 0) throw new IOException("Original LocusZoom returned " + code + ": " + tail(diagnostic));
            List<Path> files;
            try (var stream = Files.walk(stage,2)) {
                files = stream.filter(f -> f.getParent()!=null && !f.getParent().equals(stage) && Files.isRegularFile(f)).toList();
            }
            Path pdf = product(files,"",".pdf",true);
            verifyPdf(pdf);
            Path markers = product(files,"temp_metal_",".txt",true);
            manifest.put("plotted_marker_rows", verifyMarkers(markers,region));
            Files.copy(markers,out.resolve("markers.tsv"));
            Files.copy(pdf,out.resolve("locus.pdf"));
            if (ld != null) {
                Path pairs = product(files,"temp_user_ld_","",true);
                long count = rows(pairs);
                if (count < 1) throw new IOException("No supplied lead pairs mapped. Check lead and partner IDs against the SQLite database");
                Files.copy(pairs,out.resolve("ld.txt")); manifest.put("mapped_lead_pairs",count);
            } else warnings.add("LD was omitted. The plot has no population-specific LD coloring.");
            track(files,out,"refflat_in_region_","genes.tsv",warnings,manifest);
            track(files,out,"recomb_in_region_","recombination.tsv",warnings,manifest);
            diagnostic.lines().filter(s -> s.stripLeading().toLowerCase(Locale.ROOT).startsWith("warning"))
                    .distinct().limit(10).forEach(warnings::add);
            manifest.put("upstream","LocusZoom 1.4 (05/01/2017)");
            manifest.put("launcher_sha256",FollowupSupport.hash(launcher));
            manifest.put("database_sha256",FollowupSupport.hash(db));
            manifest.put("input_sha256",FollowupSupport.hash(input));
            manifest.put("marker_output_scale","negative log10 P");
        } finally { FollowupSupport.removeTree(stage); }
    }

    private static Path source(Map<String,String> options,String name) throws IOException {
        Path path = Path.of(FollowupSupport.required(options,name)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Restore the local --"+name+" file");
        return path;
    }
    private static Path launcher(Map<String,String> o) throws IOException {
        String name = o.getOrDefault("executable",System.getenv().getOrDefault("LOCUSZOOM_EXECUTABLE","locuszoom"));
        Path path = Path.of(name);
        if (!path.isAbsolute() && path.getParent()==null && !Files.isRegularFile(path)) {
            for (String part : System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator))) {
                Path candidate = Path.of(part).resolve(name);
                if (Files.isRegularFile(candidate)) { path = candidate; break; }
            }
        }
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply --executable pointing to the installed LocusZoom 1.4 bin/locuszoom and --python for Python 2.7");
        path = path.toAbsolutePath().normalize();
        if (!path.toString().matches("[a-zA-Z0-9_./:\\\\-]+"))
            throw new IOException("LocusZoom 1.4 requires a local installation path without spaces or shell metacharacters");
        return path;
    }

    private static long prepareMetal(Path input, Path output, String marker, String pColumn, String scale) throws IOException {
        if (marker.equals(pColumn)) throw new IOException("Select distinct marker and P columns");
        try (var reader = FollowupSupport.textReader(input); var writer = Files.newBufferedWriter(output)) {
            String first = reader.readLine();
            if (first==null) throw new IOException("Empty association table");
            List<String> header = Arrays.asList(first.split("\t",-1));
            int m = field(header,marker), p = field(header,pColumn);
            writer.write("MarkerName\tP-value\n");
            long n=0;
            for (String line; (line=reader.readLine())!=null;) {
                String[] t = line.split("\t",-1);
                if (t.length!=header.size() || !MARKER.matcher(t[m]).matches())
                    throw new IOException("Invalid marker or column count on association line "+(n+2));
                try {
                    BigDecimal value = new BigDecimal(t[p]);
                    if (value.signum()<0 || (scale.equals("raw") && (value.signum()==0 || value.compareTo(BigDecimal.ONE)>0)))
                        throw new NumberFormatException();
                } catch (NumberFormatException ex) { throw new IOException("Invalid "+scale+" P on association line "+(n+2)); }
                writer.write(t[m]+"\t"+t[p]+"\n"); n++;
            }
            if (n==0) throw new IOException("Association table contains no records");
            return n;
        }
    }
    private static int field(List<String> header,String name) throws IOException {
        int i=header.indexOf(name);
        if (i<0 || i!=header.lastIndexOf(name)) throw new IOException("A unique column is required: "+name);
        return i;
    }
    private static long prepareLd(Path input,Path output,String lead) throws IOException {
        try (var reader=FollowupSupport.textReader(input); var writer=Files.newBufferedWriter(output)) {
            String line=reader.readLine();
            if (line==null) throw new IOException("Empty LD table");
            List<String> h=Arrays.asList(line.strip().toLowerCase(Locale.ROOT).split("\\s+"));
            int a=field(h,"snp1"),b=field(h,"snp2"),d=field(h,"dprime"),r=field(h,"rsquare");
            writer.write("snp1\tsnp2\tdprime\trsquare\n");
            long count=0;
            while ((line=reader.readLine())!=null) {
                String[] t=line.strip().split("\\s+");
                if (t.length!=h.size() || !MARKER.matcher(t[a]).matches() || !MARKER.matcher(t[b]).matches())
                    throw new IOException("Invalid LD pair or column count");
                double r2=Double.parseDouble(t[r]);
                if (!(r2>=0 && r2<=1)) throw new IOException("LD rsquare must lie between zero and one");
                if (!t[d].equals("NA")) {
                    double dp=Double.parseDouble(t[d]);
                    if (!(dp>=-1 && dp<=1)) throw new IOException("LD dprime must lie between -1 and 1 or be NA");
                }
                if (t[a].equals(lead) || t[b].equals(lead)) {
                    writer.write(String.join("\t",t[a],t[b],t[d],t[r])+"\n"); count++;
                }
            }
            if (count==0) throw new IOException("No LD pair has the exact requested lead marker");
            return count;
        }
    }
    private static int process(List<String> command,List<String> args,Path dir,Path log,int timeout) throws Exception {
        List<String> full=new ArrayList<>(command); full.addAll(args);
        Process child;
        try { child=new ProcessBuilder(full).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch(IOException ex) { throw new VariantScoreAnalysis.Unavailable("Cannot start the configured launcher. Check --python and --executable"); }
        try {
            if (child.waitFor(timeout,TimeUnit.SECONDS)) return child.exitValue();
            throw new IOException("Original LocusZoom timed out. Check local R and increase --timeout if needed");
        } finally {
            if (child.isAlive()) { child.descendants().forEach(ProcessHandle::destroyForcibly); child.destroyForcibly(); }
        }
    }
    private static String tail(String s) { return s.substring(Math.max(0,s.length()-600)).strip(); }
    private static Path product(List<Path> files,String prefix,String suffix,boolean required) throws IOException {
        var matches=files.stream().filter(f->f.getFileName().toString().startsWith(prefix) && f.getFileName().toString().endsWith(suffix)).toList();
        if (matches.size()>1 || (required && matches.isEmpty()))
            throw new IOException("Original output "+prefix+"*"+suffix+" was missing or ambiguous. Check local database, marker IDs and R dependencies");
        return matches.isEmpty()?null:matches.get(0);
    }
    private static long rows(Path file) throws IOException {
        try (var lines=Files.lines(file)) { return lines.skip(1).filter(s->!s.isBlank()).count(); }
    }
    private static void track(List<Path> files,Path out,String prefix,String name,List<String> warnings,Map<String,Object> manifest) throws IOException {
        Path file=product(files,prefix,".txt",false);
        long count=file==null?0:rows(file);
        if (count==0) warnings.add("No "+name+" records were exported by the local LocusZoom database for this interval.");
        if (file!=null) Files.copy(file,out.resolve(name));
        manifest.put(name+"_rows",count);
    }
    private static long verifyMarkers(Path file,Region region) throws IOException {
        try(var reader=Files.newBufferedReader(file)) {
            if (!"chr\tpos\tMarkerName\tP-value".equals(reader.readLine())) throw new IOException("Unexpected original marker columns");
            long n=0;
            for (String line;(line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length!=4 || !f[0].equals(region.number())) throw new IOException("Unexpected chromosome in original marker output");
                int pos=Integer.parseInt(f[1]);
                if(pos<=region.start || pos>=region.end || !f[2].equals("chr"+region.number()+":"+pos)
                        || new BigDecimal(f[3]).signum()<0) throw new IOException("Invalid original marker coordinate or transformed P");
                n++;
            }
            if(n==0) throw new IOException("No measured markers mapped inside the requested region");
            return n;
        }
    }
    private static void verifyPdf(Path file) throws IOException {
        try(var pdf=new RandomAccessFile(file.toFile(),"r")) {
            if(pdf.length()<100 || !pdf.readLine().startsWith("%PDF-")) throw new IOException("Invalid LocusZoom PDF header");
            int size=(int)Math.min(1024L,pdf.length()); pdf.seek(pdf.length()-size);
            byte[] tail=new byte[size];pdf.readFully(tail);
            if(!new String(tail,StandardCharsets.ISO_8859_1).contains("%%EOF")) throw new IOException("Incomplete LocusZoom PDF");
        }
    }
}

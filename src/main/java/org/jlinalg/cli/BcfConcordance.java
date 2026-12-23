/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.VariantScoreAnalysis.Unavailable;

/** R047, Supplementary Note 3 and Table S2. Local sample comparisons only. */
final class BcfConcordance {
    private record Pair(String chromosome, Path first, Path second, String sample) {}
    private final Map<Path,Pin> pins = new LinkedHashMap<>();
    private final Map<Path,Path> indexes = new LinkedHashMap<>();
    private final Map<Path,Set<String>> rosters = new HashMap<>();
    private final Path dir;
    private final Map<String,Object> meta;
    private final String executable;
    private final int timeout;
    private int stage;

    static int run(Map<String,String> opts, PrintStream out, PrintStream err) {
        return VariantScoreAnalysis.execute("bcftools-study","stats",
                Map.of("out",FollowupSupport.required(opts,"out")),out,err,(dir,meta,warnings) ->
                    new BcfConcordance(opts,dir,meta).compare(opts,warnings));
    }

    private BcfConcordance(Map<String,String> opts, Path dir, Map<String,Object> meta) throws Exception {
        this.dir = dir;
        this.meta = meta;
        timeout = FollowupSupport.integer(opts,"timeout",21600,1,Integer.MAX_VALUE);
        if (!"1.9".equals(opts.get("version")))
            throw new IOException("R047 stats requires explicit --version 1.9");
        Path binary = Path.of(opts.getOrDefault("executable",
                System.getProperty("user.home")+"/.local/opt/omicsmatic/bcftools-studies/1.9/bin/bcftools"));
        String action = "Supply --executable pointing to BCFtools 1.9 built with HTSlib 1.9";
        if (!Files.isRegularFile(binary) || !Files.isExecutable(binary)) throw new Unavailable(action);
        executable = pin(binary).toString();
        Path version = dir.resolve("version.txt");
        try {
            call("version",version,List.of("--version"));
        } catch (IOException error) {
            throw new Unavailable(action+". "+error.getMessage());
        }
        List<String> lines = Files.readAllLines(version);
        if (lines.size()<2 || !lines.get(0).equals("bcftools 1.9") || !lines.get(1).equals("Using htslib 1.9"))
            throw new Unavailable(action);
    }

    private Path pin(Path path) throws IOException {
        Path key = path.toAbsolutePath().normalize();
        if (key.toString().matches("(?s).*[\\t\\n\\r].*")) throw new IOException("Use paths without tabs or line breaks");
        Pin saved = pins.get(key);
        if (saved==null) pins.put(key,Pin.read(key));
        else saved.check();
        return key;
    }

    static Path index(Path file) throws IOException {
        boolean bcf = file.toString().endsWith(".bcf");
        if (!bcf && !file.toString().endsWith(".vcf.gz"))
            throw new IOException("Provide BGZF .vcf.gz or .bcf inputs");
        Path csi = Path.of(file+".csi"), tbi = Path.of(file+".tbi");
        boolean c = Files.exists(csi, LinkOption.NOFOLLOW_LINKS);
        boolean t = Files.exists(tbi, LinkOption.NOFOLLOW_LINKS);
        if (t && (bcf || c)) throw new IOException("Supply one matching index. BCF accepts only CSI");
        Path path = c ? csi : tbi;
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new Unavailable("Restore a readable "+(bcf ? "CSI" : "TBI or CSI")+" index for "+file);
        if (Files.getLastModifiedTime(path).compareTo(Files.getLastModifiedTime(file))<0)
            throw new IOException("Rebuild the older index for "+file);
        return path;
    }

    private Path variants(Path file) throws IOException {
        Path data = pin(file);
        Path idx = pin(index(data));
        Path old = indexes.putIfAbsent(data,idx);
        if (old!=null && !idx.equals(old)) throw new IOException("Index selection changed for "+file);
        return data;
    }

    static Set<String> select(String sample, Set<String> a, Set<String> b) throws IOException {
        if ("-".equals(sample)) {
            if (a.isEmpty() || !a.equals(b) || !a.stream().allMatch(SevenBridgesNrdReport::validId))
                throw new IOException("For '-' supply identical nonempty sample sets with supported IDs or name a matched sample");
            return a;
        }
        if (!SevenBridgesNrdReport.validId(sample) || !a.contains(sample) || !b.contains(sample))
            throw new IOException("Name one supported sample present in both files");
        return Set.of(sample);
    }

    private static long number(String field) throws IOException {
        if (field.matches("[0-9]{1,19}")) {
            try { return Long.parseLong(field); }
            catch (NumberFormatException overflow) { /* reject below */ }
        }
        throw new IOException("Expected a nonnegative integer, found "+field);
    }

    static Map<String,Long> dictionary(Path fai) throws IOException {
        var contigs = new LinkedHashMap<String,Long>();
        try (var input = Files.newBufferedReader(fai)) {
            for (String line; (line=input.readLine())!=null;) {
                String[] fields = line.split("\t",-1);
                if (fields.length!=5 || fields[0].isBlank() || number(fields[1])==0 || number(fields[2])==0
                        || number(fields[3])==0 || number(fields[4])<number(fields[3])
                        || contigs.put(fields[0],number(fields[1]))!=null)
                    throw new IOException("Invalid reference .fai. Regenerate from the uncompressed FASTA");
            }
        }
        if (contigs.isEmpty()) throw new IOException("Empty FASTA index");
        return contigs;
    }

    static void targets(Path bed, Map<String,Long> dictionary, Set<String> chromosomes) throws IOException {
        if (!bed.toString().endsWith(".bed")) throw new IOException("Use a plain three-column .bed file");
        String previous = null;
        var seen = new HashSet<String>();
        long end = 0;
        try (var input = Files.newBufferedReader(bed)) {
            for (String line; (line=input.readLine())!=null;) {
                String[] f = line.split("\t",-1);
                if (f.length!=3 || !dictionary.containsKey(f[0]) || !chromosomes.contains(f[0]))
                    throw new IOException("Check --targets contigs and three tab-separated BED columns");
                if (!f[0].equals(previous)) {
                    if (!seen.add(f[0])) throw new IOException("Keep BED rows for each contig together");
                    end = 0;
                    previous = f[0];
                }
                long start = number(f[1]), stop = number(f[2]);
                if (start<end || start>=stop || stop>dictionary.get(f[0]) || stop>Integer.MAX_VALUE)
                    throw new IOException("Check BED order, overlap and zero-based half-open bounds");
                end = stop;
            }
        }
        if (seen.isEmpty() || !seen.equals(chromosomes))
            throw new IOException("Give BED targets for exactly the listed chromosomes");
    }

    static long shared(Path path) throws IOException {
        var counts = new HashMap<String,Long>();
        var keys = Set.of("number of records:", "number of SNPs:", "number of indels:");
        try (var input = Files.newBufferedReader(path)) {
            for (String line; (line=input.readLine())!=null;) {
                if (!line.startsWith("SN\t2\t")) continue;
                String[] f = line.split("\t",-1);
                if (keys.contains(f[2]) && (f.length!=4 || counts.put(f[2],number(f[3]))!=null))
                    throw new IOException("Malformed or repeated shared-site count in "+path.getFileName());
            }
        }
        if (!counts.keySet().equals(keys)) throw new IOException("Missing shared-site counts in set 2");
        long total = counts.get("number of records:");
        if (counts.values().stream().anyMatch(n -> n>total)) throw new IOException("Impossible shared-site count");
        return total;
    }

    private void call(String phase, Path stdout, List<String> args) throws Exception {
        var command = new ArrayList<>(List.of(executable));
        command.addAll(args);
        String label = (++stage)+"-"+phase;
        Path log = dir.resolve(label+".log");
        try {
            HtsToolsCli.checked(command,dir,label,stdout,timeout,meta);
        } catch (IOException failed) {
            String reason = Files.isRegularFile(log) ? AnalysisFileSupport.diagnostic(log) : "";
            throw new IOException("BCFtools "+phase+" failed. "+failed.getMessage().split(";")[0]+" "+reason,failed);
        }
        // Some HTSlib read errors leave exit status zero.
        if (Files.size(log)>0) throw new IOException("Check "+phase+" diagnostic. "+AnalysisFileSupport.diagnostic(log));
        Files.delete(log);
    }

    private Set<String> samples(Path path) throws Exception {
        if (rosters.containsKey(path)) return rosters.get(path);
        Path list = dir.resolve("query.txt");
        call("samples",list,List.of("query","-l",path.toString()));
        var names = new LinkedHashSet<String>();
        try (var in = Files.newBufferedReader(list)) {
            for (String id; (id=in.readLine())!=null;)
                if (id.isBlank() || !names.add(id)) throw new IOException("Empty or duplicate sample ID in "+path);
        }
        Files.delete(list);
        rosters.put(path,names);
        return names;
    }

    private List<Pair> pairs(Path file, Map<String,Long> contigs) throws IOException {
        var pairs = new ArrayList<Pair>();
        try (var in = FollowupSupport.textReader(file)) {
            if (!"chromosome\tfirst\tsecond\tsample".equals(in.readLine()))
                throw new IOException("Use the TSV header chromosome, first, second, sample");
            for (String line; (line=in.readLine())!=null;) {
                String[] row = line.split("\t",-1);
                if (row.length!=4 || !row[0].matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,254}")
                        || !contigs.containsKey(row[0]) || row[1].isBlank() || row[2].isBlank())
                    throw new IOException("Check the single reference contig and two paths on pair line "+(pairs.size()+2));
                Path first = variants(file.resolveSibling(row[1]));
                Path second = variants(file.resolveSibling(row[2]));
                if (Files.isSameFile(first,second)) throw new IOException("Comparing a file to itself is not a QC check");
                pairs.add(new Pair(row[0],first,second,row[3]));
            }
        }
        if (pairs.isEmpty()) throw new IOException("Supply at least one comparison");
        return pairs;
    }

    private void compare(Map<String,String> opts, List<String> warnings) throws Exception {
        Path reference = pin(Path.of(FollowupSupport.required(opts,"reference")));
        try (var raw = Files.newInputStream(reference)) {
            if (raw.read()!='>') throw new IOException("Supply an uncompressed FASTA starting with '>'");
        }
        Path fai = pin(Path.of(reference+".fai"));
        if (Files.getLastModifiedTime(fai).compareTo(Files.getLastModifiedTime(reference))<0)
            throw new IOException("Rebuild the older FASTA index");
        var dict = dictionary(fai);
        var pairs = pairs(pin(Path.of(FollowupSupport.required(opts,"inputs"))),dict);
        var chromosomes = new LinkedHashSet<String>();
        for (Pair pair : pairs) chromosomes.add(pair.chromosome);
        Path bed = opts.containsKey("targets") ? pin(Path.of(opts.get("targets"))) : null;
        if (bed!=null) targets(bed,dict,chromosomes);
        Path metrics = opts.containsKey("metrics") ? pin(Path.of(opts.get("metrics"))) : null;
        meta.put("comparison_profile","R047 Table S2, bcftools and HTSlib 1.9");
        meta.put("reference",reference.toString());
        meta.put("selection",bed==null ? "whole listed target contigs" : "record positions in "+bed);
        Path reports = dir.resolve("reports.tsv");
        Files.createDirectory(dir.resolve("reports"));
        int count = 0;
        try (var list = Files.newBufferedWriter(reports);
             var audit = Files.newBufferedWriter(dir.resolve("comparisons.tsv"))) {
            list.write("chromosome\treport\n");
            audit.write("line\tchromosome\tsamples\tshared_records\tfirst_sha256\tsecond_sha256\treport_sha256\n");
            for (Pair pair : pairs) {
                int line = ++count+1;
                Set<String> expected = select(pair.sample,samples(pair.first),samples(pair.second));
                var args = new ArrayList<>(List.of("stats","--collapse","snps","--apply-filters",".,PASS",
                        "-s",pair.sample,"--verbose","--fasta-ref",reference.toString(),"-r",pair.chromosome));
                if (bed!=null) args.addAll(List.of("-T",bed.toString()));
                args.add(pair.first.toString());
                args.add(pair.second.toString());
                String name = "reports/"+count+".stats";
                Path report = dir.resolve(name);
                call("stats",report,args);
                long shared = shared(report);
                if (!SevenBridgesNrdReport.read(report).keySet().equals(expected))
                    throw new IOException("Report sample roster differs from the selected IDs at line "+line);
                if (shared==0) warnings.add("NO_RESULT at line "+line+". No shared records. Verify coordinates, filters and targets.");
                list.write(pair.chromosome+"\t"+name+"\n");
                audit.write(line+"\t"+pair.chromosome+"\t"+expected.size()+"\t"+shared+"\t"
                        +pins.get(pair.first).sha256()+"\t"+pins.get(pair.second).sha256()+"\t"+FollowupSupport.hash(report)+"\n");
            }
        }
        var combine = new HashMap<String,String>();
        combine.put("input",reports.toString());
        if (metrics!=null) combine.put("metrics",metrics.toString());
        SevenBridgesNrd.combine(combine,dir,meta,warnings);
        var hashes = new LinkedHashMap<String,String>();
        for (Pin pin : pins.values()) {
            SevenBridgesNrd.verify(pin);
            hashes.put(pin.path().toString(),pin.sha256());
        }
        for (var pair : indexes.entrySet())
            if (!index(pair.getKey()).equals(pair.getValue())) throw new IOException("Index selection changed during stats");
        meta.put("input_sha256",hashes);
        meta.put("release","1.9");
        warnings.add("BCFtools groups SNPs at a position even with differing ALT. Verify allele harmonization, strand, "
                +"reference, chromosome coverage and the intended site subset. A successful comparison alone cannot establish identity. "
                +"Keep verbose reports, paths, manifests and decisions private.");
    }
}

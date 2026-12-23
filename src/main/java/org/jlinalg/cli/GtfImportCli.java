/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.GtfImport;
import org.jlinalg.sequence.GtfImport.Feature;

/** Native GTF projections for rtracklayer, including the P032 distinct lookup and left join. */
final class GtfImportCli {
    private GtfImportCli() {}

    static final String HELP = """
            rtracklayer --method gtf --gtf file.gtf.gz [--results table.tsv] --out NEW
            rtracklayer --method gtf-ranges --gtf file.gtf.gz [--attributes gene_id,gene_name,transcript_id] --out NEW
            Native Java, no R installation required. Use UTF-8 GTF and unquoted TSV files.
            gtf keeps distinct gene_id and gene_name pairs from all features in encounter order.
            Supply --results with an exact gene_id field for a left join. Versions matter.
            gtf-ranges keeps every interval in file order with selected attributes.
            Read WARNINGS.md. SKIP3 means restore an input. FAIL2 means correct inputs or options.
            Always retry in a new directory. See docs/literature/gtf-import.md.
            """;

    private static final List<String> FIXED = List.of("seqnames","start","end","width","strand",
            "source","type","score","phase");
    private record Pair(String id, String name) {}
    private record Match(int pairRow, String name) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String[] local = Arrays.stream(args).filter(a -> !a.equals("--no-config") && !a.equals("--no-log"))
                    .toArray(String[]::new);
            var opts = FollowupSupport.options(local, Set.of("method","gtf","results","attributes","out"));
            String method = FollowupSupport.required(opts,"method");
            return VariantScoreAnalysis.execute("rtracklayer", method,
                    Map.of("out",FollowupSupport.required(opts,"out")),out,err,
                    (dir,manifest,warnings) -> analyze(method,opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See rtracklayer --method gtf --help.");
            return 2;
        }
    }

    private static void analyze(String method, Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        boolean ranges = method.equals("gtf-ranges");
        if (ranges && opts.containsKey("results") || !ranges && opts.containsKey("attributes"))
            throw new IOException("Use --results with gtf and --attributes with gtf-ranges");
        if (!opts.containsKey("gtf")) throw new VariantScoreAnalysis.Unavailable("Supply --gtf FILE.gtf or FILE.gtf.gz");
        List<AnalysisFileSupport.Pin> pins = new ArrayList<>();
        for (String key : List.of("gtf","results")) {
            if (opts.containsKey(key)) {
                var pin = AnalysisFileSupport.input(opts,key);
                pins.add(pin);
                meta.put(key+"_sha256",pin.sha256());
            }
        }
        meta.put("engine","native-java");
        meta.put("method",method);
        var counts = new TreeMap<String,Long>();
        var repeated = new TreeMap<String,Long>();
        long records;
        try (var reader = FollowupSupport.textReader(pins.get(0).path())) {
            if (ranges) {
                var keys = List.of(opts.getOrDefault("attributes","gene_id,gene_name,transcript_id").split(",",-1));
                if (keys.size()>256 || !Collections.disjoint(keys,FIXED)
                        || new HashSet<>(keys).size()!=keys.size()
                        || keys.stream().anyMatch(k -> k.isBlank() || !k.equals(k.strip())
                                || k.chars().anyMatch(Character::isISOControl)))
                    throw new IOException("Use 1 to 256 unique attribute names distinct from interval columns");
                meta.put("attributes",keys);
                records = ranges(reader,dir,keys,counts,repeated,warnings);
            } else {
                var pairs = new LinkedHashSet<Pair>();
                records = GtfImport.read(reader, feature -> {
                    count(feature,counts);
                    pairs.add(new Pair(last(feature,"gene_id",repeated),last(feature,"gene_name",repeated)));
                    if (pairs.size()>2_000_000) throw new IOException("More than two million distinct gene pairs");
                });
                if (pairs.stream().noneMatch(p -> p.id != null) || pairs.stream().noneMatch(p -> p.name != null))
                    throw new IOException("Check that both gene_id and gene_name attributes occur in the GTF");
                var matches = genes(dir,pairs,meta,warnings);
                if (pins.size()==2) join(dir,pins.get(1).path(),matches,meta,warnings);
            }
        }
        if (records==0) throw new IOException("Supply a GTF containing annotation records");
        meta.put("records",records);
        meta.put("feature_counts",counts);
        meta.put("repeated_attributes",repeated);
        if (!repeated.isEmpty()) warnings.add("REPEATED ATTRIBUTES. Used the final value per record as in rtracklayer. "
                + "Inspect the manifest for affected fields and counts.");
        try (var writer = Files.newBufferedWriter(dir.resolve("types.tsv"))) {
            writer.write("type\trecords\n");
            for (var e : counts.entrySet()) writer.write(e.getKey()+"\t"+e.getValue()+"\n");
        }
        for (var pin : pins) {
            pin.check();
            if (!FollowupSupport.hash(pin.path()).equals(pin.sha256()))
                throw new IOException("Input changed. Restore " + pin.path());
            pin.check();
        }
    }

    private static void count(Feature feature, Map<String,Long> counts) throws IOException {
        counts.merge(feature.type(),1L,Long::sum);
        if (counts.size()>100_000) throw new IOException("Too many distinct feature types. Check the GTF columns");
    }

    private static String last(Feature feature, String key, Map<String,Long> repeated) {
        List<String> values = feature.attributes().get(key);
        if (values==null) return null;
        if (values.size()>1) repeated.merge(key,1L,Long::sum);
        return values.get(values.size()-1);
    }

    private static String show(Object value) { return value==null ? "NA" : value.toString(); }

    private static long ranges(BufferedReader reader, Path dir, List<String> keys, Map<String,Long> counts,
                               Map<String,Long> repeated, List<String> warnings) throws IOException {
        var absent = new LinkedHashSet<>(keys);
        long records;
        try (var writer = Files.newBufferedWriter(dir.resolve("ranges.tsv"))) {
            writer.write(String.join("\t",FIXED)+"\t"+String.join("\t",keys)+"\n");
            records = GtfImport.read(reader, f -> {
                count(f,counts);
                writer.write(f.seqname()+"\t"+f.start()+"\t"+f.end()+"\t"+(f.end()-f.start()+1)+"\t"
                        +f.strand()+"\t"+(f.source().equals(".") ? "NA" : f.source())+"\t"+f.type()+"\t"
                        +show(f.score())+"\t"+show(f.phase()));
                for (String key : keys) {
                    String value = last(f,key,repeated);
                    if (value!=null) absent.remove(key);
                    writer.write('\t');
                    writer.write(show(value));
                }
                writer.write('\n');
            });
        }
        if (!absent.isEmpty()) warnings.add("ABSENT ATTRIBUTES. Check spellings for " + absent
                + ". No values occurred in the annotation.");
        warnings.add("RANGE IMPORT. Confirm the assembly before using these one-based inclusive coordinates. "
                + "NA denotes an absent value or the literal text NA. Consult the input to distinguish them.");
        return records;
    }

    private static Map<String,List<Match>> genes(Path dir, Set<Pair> pairs, Map<String,Object> meta,
                                                 List<String> warnings) throws IOException {
        Map<String,List<Match>> matches = new HashMap<>();
        int n=0, partial=0;
        try (var data = Files.newBufferedWriter(dir.resolve("genes.tsv"));
             var status = Files.newBufferedWriter(dir.resolve("gene-status.tsv"))) {
            data.write("gene_id\tgene_name\n");
            status.write("pair_row\tgene_id_missing\tgene_name_missing\n");
            for (Pair p : pairs) {
                data.write(show(p.id)+"\t"+show(p.name)+"\n");
                status.write(++n+"\t"+(p.id==null)+"\t"+(p.name==null)+"\n");
                if (p.id==null || p.name==null) partial++;
                matches.computeIfAbsent(p.id,k -> new ArrayList<>()).add(new Match(n,p.name));
            }
        }
        long multiple = matches.values().stream().filter(l -> l.size()>1).count();
        meta.put("pairs",n);
        meta.put("id_keys",matches.size());
        meta.put("incomplete_pairs",partial);
        meta.put("multi_name_keys",multiple);
        if (partial>0) warnings.add("INCOMPLETE ANNOTATIONS. Check gene-status.tsv for " + partial
                + " pairs with absent fields. Literal NA and missing values have separate flags.");
        if (multiple>0) warnings.add("MULTIPLE NAMES. " + multiple + " keys have several annotations. "
                + "When joining, review join-audit.tsv before counting. Each match produces one row per distinct pair.");
        warnings.add("EXACT GENE IDS. Check the release and version suffixes. All GTF feature types contribute. "
                + "A gene name may occur under multiple different identifiers.");
        return matches;
    }

    private static void join(Path dir, Path table, Map<String,List<Match>> lookup,
                             Map<String,Object> meta, List<String> warnings) throws IOException {
        long input=0, output=0, unmatched=0, expanded=0, missing=0, characters=0;
        try (var in = FollowupSupport.textReader(table);
             var data = Files.newBufferedWriter(dir.resolve("annotated.tsv"));
             var audit = Files.newBufferedWriter(dir.resolve("join-audit.tsv"))) {
            String first = in.readLine();
            if (first==null || first.length()>2_000_000) throw new IOException("Check the results header");
            var fields = Arrays.asList(first.split("\t",-1));
            int index = fields.indexOf("gene_id");
            if (index<0 || fields.stream().anyMatch(String::isBlank) || new HashSet<>(fields).size()!=fields.size())
                throw new IOException("Supply unique, nonblank result headers including gene_id");
            String added = "gene_name";
            if (fields.contains("gene_name")) {
                if (fields.contains("gene_name.x") || fields.contains("gene_name.y"))
                    throw new IOException("Rename conflicting gene_name.x and gene_name.y columns in results");
                fields.set(fields.indexOf("gene_name"),"gene_name.x");
                added = "gene_name.y";
                warnings.add("EXISTING NAME. gene_name.x is from the supplied table and gene_name.y is from the GTF.");
            }
            data.write(String.join("\t",fields)+"\t"+added+"\n");
            audit.write("output_row\tinput_row\tpair_row\tmatches\tstatus\n");
            String line;
            while ((line=in.readLine())!=null) {
                input++;
                if (line.length()>2_000_000 || line.indexOf('\uFFFD')>=0)
                    throw new IOException("Check results row "+input+" for invalid UTF-8 or excessive length");
                String[] row = line.split("\t",-1);
                if (row.length!=fields.size()) throw new IOException("Check field count at results row "+input);
                String key = row[index].isEmpty() ? null : row[index];
                if (key==null) missing++;
                var hits = lookup.get(key);
                int size = hits==null ? 0 : hits.size();
                if (size==0) unmatched++;
                if (size>1) expanded++;
                for (int j=0;j<Math.max(1,size);j++) {
                    Match hit = size==0 ? null : hits.get(j);
                    String label = hit==null ? null : hit.name;
                    characters += line.length()+2L+show(label).length();
                    if (++output>10_000_000 || characters>4_000_000_000L)
                        throw new IOException("Join exceeds 10 million rows or 4 billion characters. Inspect duplicate keys");
                    data.write(line);
                    data.write('\t');
                    data.write(show(label));
                    data.write('\n');
                    String state = hit==null ? "unmatched" : label==null ? "missing_name" : "matched";
                    audit.write(output+"\t"+input+"\t"+(hit==null ? "NA" : hit.pairRow)+"\t"+size+"\t"+state+"\n");
                }
            }
        }
        meta.put("input_rows",input);
        meta.put("output_rows",output);
        meta.put("expanded_inputs",expanded);
        meta.put("unmatched",unmatched);
        meta.put("missing_keys",missing);
        if (input==0) warnings.add("EMPTY INPUT. The results table had only a header. Supply data rows for a join.");
        if (missing>0) warnings.add("MISSING IDS. " + missing + " blank gene_id values can match absent GTF keys. "
                + "Inspect join-audit.tsv before interpretation.");
        if (unmatched>0) warnings.add("UNMATCHED. Retained " + unmatched + " input rows without a match. "
                + "Check exact IDs in join-audit.tsv and confirm that the annotation release matches the results.");
        if (expanded>0) warnings.add("EXPANDED. " + expanded + " input rows had multiple matches. "
                + "Do not sum duplicated measurements.");
    }
}

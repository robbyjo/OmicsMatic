/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** The R006 review criteria applied to caller reports with harmonized exact breakpoints. */
final class StudyStatsEnFusion {
    static final String HELP = """
            study-stats enfusion --input CALLERS.tsv [--known-pairs PAIRS.tsv] --out NEW
              Input columns: sample gene1 chr1 pos1 strand1 gene2 chr2 pos2 strand2 caller supporting_reads background_frequency.
              Enter 1-based breakpoints, strands + or -, and an internal background frequency in [0,1]. NA marks unknown evidence.
              Use one row per caller observation and complete, ordered partner pairs (gene1 and gene2) in the optional override TSV.
              events.tsv reports caller, recurrence, distance and supporting-read criteria separately; inspect WARNINGS.md for missing evidence.
            """;
    private static final Map<String,String> CALLERS = Map.ofEntries(
            Map.entry("Arriba","Arriba"),Map.entry("arriba","Arriba"),Map.entry("CICERO","CICERO"),Map.entry("cicero","CICERO"),
            Map.entry("FusionMap","FusionMap"),Map.entry("fusionMap","FusionMap"),Map.entry("FusionCatcher","FusionCatcher"),
            Map.entry("fusionCatcher","FusionCatcher"),Map.entry("JAFFA","JAFFA"),Map.entry("jaffa","JAFFA"),
            Map.entry("MapSplice","MapSplice"),Map.entry("mapSplice","MapSplice"),Map.entry("STAR-Fusion","STAR-Fusion"),
            Map.entry("starFusion","STAR-Fusion"));
    private static final List<String> KEYS = List.of("sample","gene1","chr1","pos1","strand1","gene2","chr2","pos2","strand2");
    private static final BigDecimal MAX_FREQUENCY = new BigDecimal("0.1");
    private enum Rule { pass, fail, unknown }
    private record Pair(String gene1,String gene2) {}
    private record Key(String sample,Pair genes,String chr1,long pos1,String strand1,String chr2,long pos2,String strand2) {
        static Key from(CSVRecord r) throws IOException {
            return new Key(word(r,"sample"),new Pair(word(r,"gene1"),word(r,"gene2")),chrom(r,"chr1"),
                    positive(r,"pos1"),strand(r,"strand1"),chrom(r,"chr2"),positive(r,"pos2"),strand(r,"strand2"));
        }
        Rule distance() {
            if (!chr1.equals(chr2) || Math.abs(pos1-pos2)>200_000L) return Rule.pass;
            if (strand1.equals(".") || strand2.equals(".")) return Rule.unknown;
            return strand1.equals(strand2) ? Rule.fail : Rule.pass;
        }
    }
    private static final class Evidence {
        final SortedSet<String> callers = new TreeSet<>(), spellings = new TreeSet<>();
        final Set<String> missingReads = new HashSet<>();
        final Map<String,Long> reads = new HashMap<>();
        BigDecimal frequency;
        long rows;
        void add(CSVRecord r) throws IOException {
            String raw=word(r,"caller"), caller=canonicalCaller(raw);
            if (caller==null) throw new IOException("Unrecognized R006 caller '"+raw+"'. Supply one documented name per row.");
            rows++;callers.add(caller);spellings.add(raw);
            String support=r.get("supporting_reads").trim();
            if (missing(support)) missingReads.add(caller);
            else {
                long v=Long.parseLong(support);
                if (v<0) throw new IOException("supporting_reads must be a nonnegative integer or NA");
                reads.merge(caller,v,Math::max);
            }
            String value=r.get("background_frequency").trim();
            if (!missing(value)) {
                BigDecimal v=new BigDecimal(value);
                if (v.signum()<0 || v.compareTo(BigDecimal.ONE)>0) throw new IOException("background_frequency must be in [0,1]");
                if (frequency!=null && frequency.compareTo(v)!=0) throw new IOException("Conflicting background_frequency values for one event");
                frequency=v;
            }
        }
        Rule readRule(long max) {
            if (max>=4) return Rule.pass;
            return missingReads.isEmpty() ? Rule.fail : Rule.unknown;
        }
    }
    private StudyStatsEnFusion() {}

    static String canonicalCaller(String raw) { return CALLERS.get(raw); }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length<1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","known-pairs","out"));
            return VariantScoreAnalysis.execute("study-stats","enfusion",opts,out,err,(dir,manifest,warnings)-> {
                Path input=source(FollowupSupport.required(opts,"input"));
                String original=FollowupSupport.hash(input);
                Set<Pair> known=new HashSet<>();
                Path pairs=opts.containsKey("known-pairs")?source(opts.get("known-pairs")):null;
                String pairHash=pairs==null?null:FollowupSupport.hash(pairs);
                if (pairs!=null) read(pairs,List.of("gene1","gene2"),r->known.add(new Pair(word(r,"gene1"),word(r,"gene2"))));
                var evidence=new LinkedHashMap<Key,Evidence>();
                var required=new ArrayList<>(KEYS);required.addAll(List.of("caller","supporting_reads","background_frequency"));
                read(input,required,r->evidence.computeIfAbsent(Key.from(r),k->new Evidence()).add(r));
                if (evidence.isEmpty()) throw new IOException("Supply at least one caller observation");
                Map<String,Integer> counts=new LinkedHashMap<>();
                long unknown=0, observations=0;
                try(var table=VariantScoreAnalysis.output(dir,"events.tsv","sample","gene1","chr1","pos1","strand1","gene2",
                        "chr2","pos2","strand2","caller_count","callers","caller_spellings","input_observations","max_supporting_reads",
                        "background_frequency","caller_rule","frequency_rule","distance_rule","reads_rule","known_pair","decision")) {
                    for (var item:evidence.entrySet()) {
                        Key k=item.getKey();Evidence e=item.getValue();observations+=e.rows;
                        Rule callers=e.callers.size()>=3?Rule.pass:Rule.fail;
                        Rule freq=e.frequency==null?Rule.unknown:e.frequency.compareTo(MAX_FREQUENCY)<0?Rule.pass:Rule.fail;
                        long max=e.reads.values().stream().mapToLong(Long::longValue).max().orElse(-1);
                        Rule distance=k.distance(),support=e.readRule(max);
                        List<Rule> rules=List.of(callers,freq,distance,support);
                        boolean override=known.contains(k.genes);
                        String decision=override?"known_pair":rules.contains(Rule.fail)?"criteria_failed":rules.contains(Rule.unknown)?"incomplete":"criteria_passed";
                        counts.merge(decision,1,Integer::sum);
                        if(rules.contains(Rule.unknown)) unknown++;
                        table.printRecord(k.sample,k.genes.gene1,k.chr1,k.pos1,k.strand1,k.genes.gene2,k.chr2,k.pos2,k.strand2,
                                e.callers.size(),String.join(",",e.callers),String.join(",",e.spellings),e.rows,max<0?"NA":Long.toString(max),
                                e.frequency==null?"NA":e.frequency.toString(),callers,freq,distance,support,override,decision);
                    }
                }
                if (!original.equals(FollowupSupport.hash(input)) || (pairs!=null && !pairHash.equals(FollowupSupport.hash(pairs))))
                    throw new IOException("An input changed during analysis. Restore stable tables and rerun.");
                if(unknown>0) warnings.add(unknown+" events have incomplete criterion evidence. Inspect the individual rule columns. Provide measured support, internal frequency or strand information for a definitive assessment.");
                manifest.put("input_sha256",original);manifest.put("known_pairs_sha256",pairHash);manifest.put("input_rows",observations);
                manifest.put("events",evidence.size());manifest.put("decisions",counts);manifest.put("known_pairs_supplied",known.size());
            });
        } catch(Exception e) {err.println("FAIL2. "+e.getMessage()+". See study-stats enfusion --help.");return 2;}
    }
    private interface RowAction {void accept(CSVRecord row) throws IOException;}
    private static void read(Path path,List<String> required,RowAction action) throws IOException {
        try(var reader=Files.newBufferedReader(path);var csv=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreSurroundingSpaces(false).get().parse(reader)) {
            var header=csv.getHeaderNames();
            if(new HashSet<>(header).size()!=header.size() || !header.containsAll(required))
                throw new IOException("Check TSV headers in "+path.getFileName()+". Required: "+String.join(", ",required));
            for(var row:csv) {
                if (!row.isConsistent()) throw new IOException("Wrong field count in "+path.getFileName()+" record "+row.getRecordNumber());
                try {action.accept(row);}
                catch(IllegalArgumentException|IOException e) {throw new IOException(path.getFileName()+" record "+row.getRecordNumber()+": "+e.getMessage(),e);}
            }
        }
    }
    private static Path source(String text) throws VariantScoreAnalysis.Unavailable {
        Path p=Path.of(text).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Supply the local input table at "+p);
        return p;
    }
    private static boolean missing(String s) {return s.isEmpty() || s.equals("NA") || s.equals(".");}
    private static String word(CSVRecord r,String k) throws IOException {
        String v=r.get(k).trim();
        if (missing(v) || v.chars().anyMatch(Character::isISOControl)) throw new IOException("Missing or invalid "+k);
        return v;
    }
    private static String chrom(CSVRecord r,String k) throws IOException {
        String v=word(r,k).replaceFirst("(?i)^chr","");
        if (v.isEmpty()) throw new IOException("Empty chromosome in "+k);
        if (v.matches("0*[0-9]+")) return v.replaceFirst("^0+(?!$)","");
        if (v.equalsIgnoreCase("X") || v.equalsIgnoreCase("Y")) return v.toUpperCase(Locale.ROOT);
        if (v.equalsIgnoreCase("MT") || v.equalsIgnoreCase("M")) return "MT";
        return v;
    }
    private static String strand(CSVRecord r,String k) throws IOException {
        String v=r.get(k).trim();
        if (missing(v)) return ".";
        if (!v.equals("+")&&!v.equals("-")) throw new IOException("Use +, - or NA for "+k);
        return v;
    }
    private static long positive(CSVRecord r,String k) throws IOException {
        long value=Long.parseLong(word(r,k));if (value<=0) throw new IOException("Use a positive 1-based position for "+k);
        return value;
    }
}

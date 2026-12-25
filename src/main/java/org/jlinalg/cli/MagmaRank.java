/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.MagmaRankInput.Gene;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.PhmTables.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native preparation of weighted scDRS inputs from existing gene association results. */
final class MagmaRank {
    static final String HELP = """
        magma-tools rank --format magma|zscore|pvalue --input FILE --out NEW
          MAGMA .genes.out requires --trait NAME. TSV matrices start with GENE followed by trait names.
          Use --header implicit only for a matrix whose header omits the gene label entirely.
          [--traits TRAIT_TSV] [--sizes 1000] [--weights scdrs|raw|uniform] [--ties input|gene|error]
          [--fdr ALPHA | --fwer ALPHA] [--minimum 100] [--expressed GENE_TSV]
          [--mapping GENE_SYMBOL_TSV --unmapped error|drop]
          [--exclude-region 6:25000000-34000000 --build BUILD] (matrix requires --positions TSV)
          Inspect summary.tsv, ranking.tsv and WARNINGS.md. Use top-N.gs for downstream scoring.
          SKIP3 restore unavailable inputs. FAIL2 correct the reported error and retry in a new directory.
          See docs/literature/magma-rank.md. Gene filtering cannot recreate GWAS-level exclusions.
        """;

    private static final Set<String> INPUTS = Set.of("input","mapping","expressed","positions","traits");
    private final SortedSet<Integer> sizes = new TreeSet<>();
    private final String weights, ties;
    private final Double fdr, fwer;
    private final int minimum;
    private final MagmaRankInput data;
    private int skipped, split, shortLists, emptyIntersections;
    private long missing;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("-h","--help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var flags = Arrays.stream(args).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                    .toArray(String[]::new);
            var allowed = new HashSet<>(INPUTS);
            allowed.addAll(Set.of("out","format","trait","header","sizes","weights","ties","exclude-region",
                    "build","unmapped","minimum","fdr","fwer"));
            var opts = FollowupSupport.options(flags,allowed);
            return VariantScoreAnalysis.execute("magma-tools","rank",opts,out,err,(dir,manifest,warnings) -> {
                var pins = new TreeMap<String,Impute5Original.Pin>();
                var files = new TreeMap<String,Path>();
                for (String name : INPUTS) {
                    if (name.equals("input") || opts.containsKey(name)) {
                        var pin = input(opts,name);
                        pins.put(name,pin);
                        files.put(name,pin.path());
                    }
                }
                var job = new MagmaRank(opts,files);
                job.write(dir,manifest,warnings);
                for (var e : pins.entrySet()) {
                    e.getValue().check();
                    manifest.put(e.getKey()+"_sha256",e.getValue().sha256());
                }
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See magma-tools rank --help.");
            return 2;
        }
    }

    private static Double alpha(Map<String,String> opts, String name) throws IOException {
        if (!opts.containsKey(name)) return null;
        double a = number(opts.get(name),name);
        if (a <= 0 || a >= 1) throw new IOException("Use --" + name + " strictly between zero and one");
        return a;
    }

    private MagmaRank(Map<String,String> opts, Map<String,Path> files) throws IOException {
        weights = opts.getOrDefault("weights","scdrs");
        ties = opts.getOrDefault("ties","input");
        if (!Set.of("scdrs","raw","uniform").contains(weights)) throw new IOException("Invalid --weights");
        if (!Set.of("input","gene","error").contains(ties)) throw new IOException("Invalid --ties");
        for (String size : opts.getOrDefault("sizes","1000").split(",",-1))
            if (!sizes.add(positive(size,"sizes"))) throw new IOException("Duplicate --sizes value");
        fdr = alpha(opts,"fdr");
        fwer = alpha(opts,"fwer");
        if (fdr != null && fwer != null) throw new IOException("Choose one multiplicity filter");
        if (fdr == null && fwer == null && opts.containsKey("minimum"))
            throw new IOException("--minimum applies only with --fdr or --fwer");
        minimum = positive(opts.getOrDefault("minimum","100"),"minimum");
        data = new MagmaRankInput(opts,files);
        if (data.pvalue && weights.equals("raw")) throw new IOException("Raw Z weights require a Z column");
    }

    private record Ranked(Gene gene, double score, double p) {}
    private record Sets(String full, String expressed) {}

    private void write(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        manifest.put("weights",weights);
        manifest.put("tie_rule",ties);
        manifest.put("maxima",List.copyOf(sizes));
        manifest.put("genes",data.genes.size());
        manifest.put("traits",data.traits.size());
        manifest.put("region_exclusions",data.excluded);
        manifest.put("unmapped_dropped",data.unmapped);
        if (weights.equals("scdrs")) warnings.add("scDRS weights floor P at 1e-100, cap Z at 10 and use five "
                + "significant digits. Check the original statistics in ranking.tsv before reusing weights.");
        if (manifest.get("options") instanceof Map<?,?> opts && opts.containsKey("exclude-region"))
            warnings.add("Excluded " + data.excluded + " input spans by one-based closed overlap. "
                    + "Check build, chromosome spelling and MAGMA windows. This cannot exclude variants upstream.");
        if (data.unmapped > 0) warnings.add("Dropped " + data.unmapped + " unmapped genes before ranking. Check ranking.tsv.");
        if (fdr != null || fwer != null) warnings.add("A minimum size of " + minimum + " (bounded by each maximum) "
                + "can include genes outside the significance threshold. Check discoveries and selected separately.");
        var sets = new TreeMap<Integer,List<Sets>>();
        for (int size : sizes) sets.put(size,new ArrayList<>());
        try (var summary = output(dir,"summary.tsv","trait","maximum","eligible","missing","excluded_region",
                "unmapped","discoveries","selected","cutoff_stat","cutoff_tied","taken_at_cutoff","split_tie",
                "expressed","status");
             var rank = Files.newBufferedWriter(dir.resolve("ranking.tsv"))) {
            rank.write("trait\tgene\tsymbol\tstatistic\tp_value\trank\tstatus\texpressed\n");
            for (var entry : data.traits.entrySet())
                rank(entry.getKey(),entry.getValue(),rank,summary,sets);
        }
        for (var entry : sets.entrySet()) {
            String stem = "top-" + entry.getKey();
            writeGs(dir.resolve(stem + ".gs"),entry.getValue(),false);
            if (data.expressed != null) writeGs(dir.resolve(stem + ".expressed.gs"),entry.getValue(),true);
        }
        if (skipped > 0) warnings.add("SKIPPED " + skipped + " traits with no eligible statistics. Check summary.tsv.");
        if (missing > 0) warnings.add("Omitted " + missing + " missing trait scores before selection. Check ranking.tsv.");
        if (shortLists > 0) warnings.add(shortLists + " trait and size combinations have fewer eligible genes "
                + "than requested. Check summary.tsv before reporting set sizes.");
        if (split > 0) warnings.add(split + " boundaries split equal scores. Selected by " + ties
                + " order. Review cutoff_tied and taken_at_cutoff or use --ties error.");
        if (data.expressed != null) warnings.add("Expression intersection follows selection without replacement. "
                + emptyIntersections + " empty intersections were skipped. Check the expressed column and gene namespace.");
        warnings.add("Gene-set preparation only. Confirm GWAS exclusions, identifiers and score provenance before scoring cells.");
    }

    private static void writeGs(Path file, List<Sets> rows, boolean intersect) throws IOException {
        if (rows.isEmpty() || intersect && rows.stream().noneMatch(r -> r.expressed != null)) return;
        try (var writer = Files.newBufferedWriter(file)) {
            writer.write("TRAIT\tGENESET\n");
            for (var row : rows) {
                String line = intersect ? row.expressed : row.full;
                if (line != null) writer.write(line + "\n");
            }
        }
    }

    private void rank(String trait, int column, BufferedWriter ledger, TableWriter summary,
                      Map<Integer,List<Sets>> sets) throws IOException {
        var rows = new ArrayList<Ranked>();
        int absent = 0;
        for (Gene gene : data.genes) {
            double value = gene.values()[column];
            if (!gene.reason().equals("eligible") || Double.isNaN(value)) {
                boolean noScore = gene.reason().equals("eligible");
                if (noScore) absent++;
                row(ledger,trait,gene,value,Double.NaN,0,noScore ? "missing" : gene.reason());
            } else rows.add(new Ranked(gene,value,MagmaRankScores.probability(value,data.pvalue)));
        }
        missing += absent;
        // Preserve the supplied order of equally scored genes unless the caller requests a symbol tie break.
        Comparator<Ranked> order = Comparator.comparingDouble(Ranked::score);
        if (!data.pvalue) order = order.reversed();
        if (ties.equals("gene")) order = order.thenComparing(r -> r.gene.symbol());
        rows.sort(order);
        if (rows.isEmpty()) skipped++;
        double[] p = new double[rows.size()];
        for (int i = 0; i < rows.size(); i++) {
            var r = rows.get(i);
            p[i] = r.p;
            row(ledger,trait,r.gene,r.score,r.p,i+1,"ranked");
        }
        Integer discoveries = fdr == null && fwer == null ? null :
                MagmaRankScores.count(p,0,p.length,fdr,fwer);
        for (int maximum : sizes) {
            int n = MagmaRankScores.count(p,minimum,maximum,fdr,fwer);
            if (n == 0) {
                summary.printRecord(trait,maximum,0,absent,data.excluded,data.unmapped,"NA",0,"NA",0,0,false,"NA","no_data");
                continue;
            }
            if (rows.size() < (discoveries == null ? maximum : Math.min(minimum,maximum))) shortLists++;
            double cutoff = rows.get(n-1).score;
            int first = n-1, end = n;
            while (first > 0 && rows.get(first-1).score == cutoff) first--;
            while (end < rows.size() && rows.get(end).score == cutoff) end++;
            if (end > n) {
                if (ties.equals("error")) throw new IOException("Cutoff tie for " + trait + " at rank " + n);
                split++;
            }
            StringJoiner full = new StringJoiner(","), expressed = new StringJoiner(",");
            int matched = 0;
            for (int i = 0; i < n; i++) {
                var r = rows.get(i);
                String pair;
                try {
                    pair = r.gene.symbol() + ":" + MagmaRankScores.weight(r.score,data.pvalue,weights);
                } catch (IOException e) {
                    throw new IOException(trait + " " + r.gene.id() + ". " + e.getMessage(),e);
                }
                full.add(pair);
                if (data.expressed != null && data.expressed.contains(r.gene.symbol())) {
                    expressed.add(pair);
                    matched++;
                }
            }
            if (data.expressed != null && matched == 0) emptyIntersections++;
            sets.get(maximum).add(new Sets(trait + "\t" + full,matched > 0 ? trait + "\t" + expressed : null));
            summary.printRecord(trait,maximum,rows.size(),absent,data.excluded,data.unmapped,
                    discoveries == null ? "NA" : discoveries,n,cutoff,end-first,n-first,end>n,
                    data.expressed == null ? "NA" : matched,"ranked");
        }
    }

    private void row(BufferedWriter out, String trait, Gene gene, double value, double p,
                     int rank, String status) throws IOException {
        String present = data.expressed == null || gene.symbol() == null ? "NA"
                : Boolean.toString(data.expressed.contains(gene.symbol()));
        out.write(trait + "\t" + gene.id() + "\t" + Objects.toString(gene.symbol(),"NA") + "\t"
                + (Double.isNaN(value) ? "NA" : value) + "\t" + (Double.isNaN(p) ? "NA" : p) + "\t"
                + (rank == 0 ? "NA" : rank) + "\t" + status + "\t" + present + "\n");
    }
}

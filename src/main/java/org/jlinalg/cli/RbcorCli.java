/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.apache.commons.csv.*;
import org.jlinalg.genetics.BcorMatrix;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R042. Preserve the BCOR axes and signed values through phenotype selection. */
final class RbcorCli {
    private RbcorCli() {}

    private static final String HELP = """
            rbcor read --bcor REGION.bcor [--snps FILE [--snps2 FILE]] --out NEW
              Each file contains one 1-based BCOR index per line, without a header.
              One list selects columns only. Two select rows and columns in that order.
              Optional --format dense|sparse|packed, --threshold 0 (sparse only)
              or --packed-threshold 1000 (packed only).
            rbcor locus --bcor REGION.bcor --z REGION.z --gwas STUDY.tsv --model cohort|meta
              --lead POSITION --window BP --maf-limit FRACTION --out NEW
              Match ordered alleles in a single-chromosome .z file to exported summary rows.
              Use CHROM, GENPOS, ALLELE0, ALLELE1 with BETA, A1FREQ (cohort)
              or Effect, AC, N (meta). Keep MAF above limit and nonmissing effects.
              Only standard LDstore BCOR 1.1. Check axes.tsv before using signed LD.
              SKIP3. Restore missing files. FAIL2. Check format, order, and parameters.
              Use a new directory for each run. See docs/literature/rbcor.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var keys = switch (op) {
                case "read" -> Set.of("bcor","snps","snps2","format","threshold","packed-threshold","out");
                case "locus" -> Set.of("bcor","z","gwas","lead","window","maf-limit","model","out");
                default -> throw new IllegalArgumentException("Use rbcor read or locus");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("rbcor",op,opts,out,err,(dir,m,w) -> {
                var pins = new LinkedHashMap<String,Pin>();
                pins.put("bcor",input(opts,"bcor"));
                if (op.equals("locus")) {
                    pins.put("z",input(opts,"z"));
                    pins.put("gwas",input(opts,"gwas"));
                } else {
                    if (opts.containsKey("snps2") && !opts.containsKey("snps"))
                        throw new IOException("Specify --snps when using --snps2");
                    for (String name : List.of("snps","snps2"))
                        if (opts.containsKey(name)) pins.put(name,input(opts,name));
                }
                pins.forEach((k,p) -> m.put(k+"_sha256",p.sha256()));
                try (var b = new BcorMatrix(pins.get("bcor").path())) {
                    var a = op.equals("read") ? axes(b,opts,pins,w) : locus(b,opts,pins,dir,m,w);
                    export(b,a,dir,m,w);
                }
                for (var p : pins.values()) p.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See rbcor --help.");
            return 2;
        }
    }

    private record Axes(int[] rows, int[] cols, String format, double threshold) {}

    private static int[] indices(Pin file, int n) throws IOException {
        var list = new ArrayList<Integer>();
        try (var in = FollowupSupport.textReader(file.path())) {
            for (String s; (s = in.readLine()) != null; ) {
                int value = positive(s.strip(),"BCOR index");
                if (value > n) throw new IOException("BCOR index " + value + " exceeds " + n);
                list.add(value-1);
            }
        }
        if (list.isEmpty()) throw new IOException("Provide at least one BCOR index");
        return list.stream().mapToInt(Integer::intValue).toArray();
    }

    private static Axes axes(BcorMatrix b, Map<String,String> opts, Map<String,Pin> pins,
                             List<String> warnings) throws IOException {
        String format = opts.getOrDefault("format","dense");
        if (!Set.of("dense","sparse","packed").contains(format)) throw new IOException("Unknown --format");
        if (opts.containsKey("threshold") && !format.equals("sparse"))
            throw new IOException("Use --threshold only for sparse extraction");
        if (opts.containsKey("packed-threshold") && !format.equals("packed"))
            throw new IOException("Use --packed-threshold only for packed extraction");
        double threshold = number(opts.getOrDefault("threshold","0"),"threshold");
        if (threshold < 0) throw new IOException("Supply a nonnegative --threshold");
        int cutoff = positive(opts.getOrDefault("packed-threshold","1000"),"packed threshold");
        int[] first = pins.containsKey("snps") ? indices(pins.get("snps"),b.size()) : null;
        int[] second = pins.containsKey("snps2") ? indices(pins.get("snps2"),b.size()) : null;
        int size = first == null ? b.size() : first.length;
        if (format.equals("packed") && (second != null || size < cutoff)) {
            warnings.add("WARNING. rbcor uses dense output for two lists or below the packed threshold. Check axes.tsv.");
            format = "dense";
        }
        if (second != null) return new Axes(first,second,format,threshold);
        int[] cols = first == null ? IntStream.range(0,b.size()).toArray() : first;
        int[] rows = first == null || format.equals("packed") ? cols : IntStream.range(0,b.size()).toArray();
        return new Axes(rows,cols,format,threshold);
    }

    private record Key(int chrom, int pos, String a1, String a2) {
        String label() { return chrom+"_"+pos+"_"+a1+"_"+a2; }
        boolean inside(int lead, int window) { return Math.abs((long)pos-lead) <= window; }
    }

    private static int chrom(String s) throws IOException {
        return positive(s.startsWith("chr") ? s.substring(3) : s,"numeric chromosome");
    }

    private static List<Key> orderedVariants(BcorMatrix b, Path z) throws IOException {
        List<Key> keys = new ArrayList<>();
        try (var text = FollowupSupport.textReader(z)) {
            String line = text.readLine();
            if (line == null) throw new IOException("Empty .z file");
            var names = Arrays.asList(line.strip().split("\\s+"));
            if (!names.containsAll(List.of("chromosome","position","allele1","allele2"))
                    || names.size() != new HashSet<>(names).size())
                throw new IOException("Check .z column names");
            while ((line = text.readLine()) != null) {
                String[] f = line.strip().split("\\s+");
                if (keys.size() >= b.size() || f.length != names.size()) throw new IOException("Unexpected .z dimensions");
                var key = new Key(chrom(f[names.indexOf("chromosome")]),positive(f[names.indexOf("position")],"position"),
                        f[names.indexOf("allele1")],f[names.indexOf("allele2")]);
                var v = b.variant(keys.size());
                if (key.chrom != chrom(v.chromosome()) || key.pos != v.position()
                        || !key.a1.equals(v.allele1()) || !key.a2.equals(v.allele2())
                        || (!keys.isEmpty() && keys.get(0).chrom != key.chrom))
                    throw new IOException("Check .z and BCOR chromosome, row order and alleles at index " + (keys.size()+1));
                keys.add(key);
            }
        }
        if (keys.size() != b.size() || new HashSet<>(keys).size() != keys.size())
            throw new IOException("Expected one unique .z variant per BCOR row");
        return keys;
    }

    private static boolean missing(String s) {
        return s.isBlank() || s.equals("NA") || s.equals("NaN");
    }

    private static Axes locus(BcorMatrix b, Map<String,String> opts, Map<String,Pin> pins, Path dir,
                              Map<String,Object> m, List<String> warnings) throws IOException {
        int lead = positive(FollowupSupport.required(opts,"lead"),"lead");
        int window = Integer.parseInt(FollowupSupport.required(opts,"window"));
        double limit = number(FollowupSupport.required(opts,"maf-limit"),"MAF limit");
        if (window < 0 || limit < 0 || limit >= 0.5) throw new IOException("Require window >= 0 and 0 <= MAF limit < 0.5");
        boolean meta = switch (FollowupSupport.required(opts,"model")) {
            case "meta" -> true;
            case "cohort" -> false;
            default -> throw new IOException("Use --model cohort or meta");
        };
        List<Key> keys = orderedVariants(b,pins.get("z").path());
        Set<Key> candidates = new HashSet<>(keys);
        String beta = meta ? "Effect" : "BETA";
        var freq = new HashMap<Key,Double>();
        var effects = new HashMap<Key,Double>();
        try (var table = open(pins.get("gwas").path(),"CHROM","GENPOS","ALLELE0","ALLELE1",beta,
                meta ? "AC" : "A1FREQ")) {
            if (meta && !table.getHeaderNames().contains("N")) throw new IOException("Meta summary requires N");
            for (var row : table) {
                if (chrom(field(row,"CHROM")) != keys.get(0).chrom) continue;
                var k = new Key(keys.get(0).chrom,positive(field(row,"GENPOS"),"GENPOS"),
                        field(row,"ALLELE0"),field(row,"ALLELE1"));
                if (!k.inside(lead,window) || !candidates.contains(k)) continue;
                String f = row.get(meta ? "AC" : "A1FREQ");
                if (missing(f) || (meta && missing(row.get("N")))) continue;
                double af = number(f,meta ? "AC" : "A1FREQ");
                if (meta) af /= 2.0 * positive(row.get("N"),"sample count");
                if (af < 0 || af > 1) throw new IOException("Allele frequency outside [0,1] at " + k.label());
                double maf = Math.min(af,1-af);
                if (!(maf > limit)) continue;
                if (freq.put(k,maf) != null) throw new IOException("Multiple GWAS matches for " + k.label());
                if (!missing(row.get(beta))) effects.put(k,number(row.get(beta),"effect"));
            }
        }
        List<Integer> keep = new ArrayList<>();
        try (var report = output(dir,"selection.tsv","bcor_index","variant","status","maf","beta")) {
            for (int i=0; i<keys.size(); ++i) {
                Key key = keys.get(i);
                String status = !key.inside(lead,window) ? "outside-window" : !freq.containsKey(key) ? "no-eligible-match"
                        : !effects.containsKey(key) ? "missing-beta" : "retained";
                if (effects.containsKey(key)) keep.add(i);
                report.printRecord(i+1,key.label(),status,Objects.toString(freq.get(key),"NA"),Objects.toString(effects.get(key),"NA"));
            }
        }
        if (keep.isEmpty()) throw new IOException("No eligible variants. Check window, MAF, allele order and effects");
        if (keep.size() < b.size()) warnings.add("WARNING. Kept " + keep.size() + " of " + b.size()
                + " BCOR variants. Review selection.tsv for exclusions. Alleles are never flipped.");
        m.put("chromosome",keys.get(0).chrom);
        m.put("lead",lead);
        m.put("window",window);
        m.put("maf_limit",limit);
        m.put("model",opts.get("model"));
        int[] selected = keep.stream().mapToInt(Integer::intValue).toArray();
        return new Axes(selected,selected,"dense",0);
    }

    private static void export(BcorMatrix b, Axes a, Path dir, Map<String,Object> m, List<String> warnings)
            throws IOException {
        try (var meta = output(dir,"variants.tsv","rsid","position","chromosome","allele1","allele2");
             var axes = output(dir,"axes.tsv","axis","index","bcor_index")) {
            for (int i=0; i<b.size(); ++i) {
                var v = b.variant(i);
                meta.printRecord(v.id(),v.position(),v.chromosome(),v.allele1(),v.allele2());
            }
            for (int i=0; i<a.rows.length; ++i) axes.printRecord("row",i+1,a.rows[i]+1);
            for (int j=0; j<a.cols.length; ++j) axes.printRecord("column",j+1,a.cols[j]+1);
        }
        boolean packed = a.format.equals("packed"), sparse = a.format.equals("sparse");
        long missing = 0, stored = 0;
        try (var file = Files.newBufferedWriter(dir.resolve(a.format+".tsv"))) {
            if (sparse) file.write("row\tcolumn\tr\n");
            for (int i=0; i<a.rows.length; ++i) {
                // For packed output, symmetry lets each row prefix serve as an upper-column prefix.
                for (int j=0; j<(packed ? i+1 : a.cols.length); ++j) {
                    double r = b.correlation(a.rows[i],a.cols[j]);
                    if (Double.isNaN(r)) ++missing;
                    if (sparse) {
                        if (!(Math.abs(r) > a.threshold)) continue;
                        file.write((i+1)+"\t"+(j+1)+"\t");
                    } else if (!packed && j>0) file.write('\t');
                    file.write(Double.isNaN(r) ? "NA" : Double.toString(r));
                    if (sparse || packed) file.write('\n');
                    ++stored;
                }
                if (!sparse && !packed) file.write('\n');
            }
        }
        try (var shape = output(dir,"shape.tsv","samples","variants","rows","columns","format","stored","missing")) {
            shape.printRecord(b.samples(),b.size(),a.rows.length,a.cols.length,a.format,stored,missing);
        }
        if (missing > 0) warnings.add("WARNING. " + missing + " missing correlation entries "
                + (sparse ? "omitted as in rbcor sparse output. Reread dense to locate them."
                          : "retained as NA. Check them before fine-mapping."));
        m.put("format",a.format);
        m.put("bytes_per_correlation",b.bytesPerCorrelation());
        m.put("samples",b.samples());
        m.put("variants",b.size());
        m.put("rows",a.rows.length);
        m.put("columns",a.cols.length);
        if (sparse) m.put("threshold",a.threshold);
        m.put("stored_entries",stored);
        m.put("missing_entries",missing);
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Prepare overlapping R010 burden sets from already resolved human annotations. */
final class MetaboliteMasksCli {
    private MetaboliteMasksCli() {}

    static final String HELP = """
            metabolite-masks build --input annotated.tsv --out NEW --plof-base hc|vep-high|all
              --mask-five damaging-missense|vep-high|union
              [--cadd-cutoff 20] [--revel-cutoff 0.5] [--bins 0.00005,0.005]
              [--missing-scores error|exclude] [--chromosome 1..22|X]
              Supply id, gene, chr, position, consequence, plof, loftee, vep_impact,
              cadd_phred and revel. Optional maf is for a preview only. Use one most
              severe protein-coding annotation per variant/gene, plof 0/1, LOFTEE HC/LC/NA,
              and NA for missing scores. Supply original genotype IDs and a single assembly.
              Writes REGENIE annotations, set lists and mask definitions. Synonymous controls
              are separate. No cloud jobs or association tests are run. See metabolite-masks.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("build")) throw new IllegalArgumentException("Use metabolite-masks build");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input","out","plof-base","mask-five","cadd-cutoff","revel-cutoff",
                            "bins","missing-scores","chromosome"));
            return VariantScoreAnalysis.execute("metabolite-masks", "build", opts, out, err,
                    (dir, manifest, warnings) -> build(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See metabolite-masks --help.");
            return 2;
        }
    }

    private static String choice(String s, String field, String... allowed) throws IOException {
        if (s != null && List.of(allowed).contains(s)) return s;
        throw new IOException("Use " + field + " " + String.join("|", allowed));
    }

    private static String chrom(String s) throws IOException {
        if (s.matches("[1-9]|1[0-9]|2[0-2]|X")) return s;
        throw new IOException("Use chromosome 1 to 22 or X without a chr prefix");
    }

    private static String token(CSVRecord row, String name) throws IOException {
        String text = field(row,name);
        if (!text.matches("[a-zA-Z0-9_][a-zA-Z0-9_:./+*-]*") || text.equals("NA"))
            throw new IOException("Use unambiguous " + name + " tokens without whitespace or commas");
        return text;
    }

    private static BigDecimal decimal(String text, String key, String upper) throws IOException {
        try {
            BigDecimal n = new BigDecimal(text);
            if (n.signum() >= 0 && n.compareTo(new BigDecimal(upper)) <= 0
                    && (n.signum() == 0 || n.doubleValue() > 0)) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Supply " + key + " between 0 and " + upper);
    }

    private static BigDecimal score(CSVRecord row, String key, String upper) throws IOException {
        String value = field(row,key);
        return value.equals("NA") ? null : decimal(value,key,upper);
    }

    private static final List<String> NAMES = List.of("M1","M2","M3a","M3b","M4a","M4b","SYN");
    private record Key(String id, String gene) {}
    private record Locus(String chr, int position) {}
    private record Policy(String base, String fifth, BigDecimal cadd, BigDecimal revel, boolean exclude) {}

    private static int assign(CSVRecord row, Policy policy, int[] missing) throws IOException {
        String consequence = token(row,"consequence");
        boolean missense = consequence.equals("missense_variant");
        boolean synonymous = consequence.equals("synonymous_variant");
        boolean plof = choice(field(row,"plof"),"plof","0","1").equals("1");
        String lof = choice(field(row,"loftee"),"loftee","HC","LC","NA");
        boolean high = choice(field(row,"vep_impact"),"vep_impact",
                "HIGH","MODERATE","LOW","MODIFIER").equals("HIGH");
        if ((!plof && !lof.equals("NA")) || (plof && (missense || synonymous)) || (synonymous && high))
            throw new IOException("Resolve conflicting annotations at row " + row.getRecordNumber());
        BigDecimal cadd = score(row,"cadd_phred","1000"), revel = score(row,"revel","1");
        if (synonymous) return 64;
        boolean hc = lof.equals("HC");
        if (plof && lof.equals("NA")) missing[1]++;
        boolean base = switch (policy.base) {
            case "hc" -> hc;
            case "vep-high" -> plof && high;
            default -> plof;
        };
        boolean damaging = missense && ((cadd != null && cadd.compareTo(policy.cadd) > 0)
                || (revel != null && revel.compareTo(policy.revel) > 0));
        if (missense && !damaging && (cadd == null || revel == null)) {
            if (!policy.exclude) throw new IOException("Incomplete missense scores at row " + row.getRecordNumber()
                    + ". Supply scores or use --missing-scores exclude to omit uncertain damaging assignments");
            missing[0]++;
        }
        boolean fifth = switch (policy.fifth) {
            case "damaging-missense" -> damaging;
            case "vep-high" -> high;
            default -> high || damaging;
        };
        return (hc ? 1 : 0) | (plof && high ? 2 : 0) | (base || damaging ? 4 : 0)
                | (base || missense ? 8 : 0) | (fifth ? 16 : 0) | (missense ? 32 : 0);
    }

    private static String category(int bits) { return "A" + bits; }

    private static final class Bundle {
        final Map<String,List<String>> sets = new LinkedHashMap<>();
        final Map<String,Integer> starts = new HashMap<>();
        final SortedSet<Integer> categories = new TreeSet<>();
        final String prefix;

        Bundle(String prefix) { this.prefix = prefix; }

        void add(Key key, int position, int bits) {
            sets.computeIfAbsent(key.gene,k -> new ArrayList<>()).add(key.id);
            starts.merge(key.gene,position,Math::min);
            categories.add(bits);
        }

        void write(Path dir, Map<String,String> chrom, List<String> warnings) throws IOException {
            if (sets.isEmpty()) {
                Files.delete(dir.resolve(prefix + "annotations.txt"));
                return;
            }
            try (var set = Files.newBufferedWriter(dir.resolve(prefix + "sets.txt"));
                 var masks = Files.newBufferedWriter(dir.resolve(prefix + "masks.txt"))) {
                for (var entry : sets.entrySet()) {
                    String name = entry.getKey();
                    set.write(name + "\t" + chrom.get(name) + "\t" + starts.get(name)
                            + "\t" + String.join(",",entry.getValue()) + "\n");
                }
                for (int i=0;i<NAMES.size();i++) {
                    if (prefix.isEmpty() ? i == 6 : i != 6) continue;
                    List<String> labels = new ArrayList<>();
                    for (int bits : categories) if ((bits & (1<<i)) != 0) labels.add(category(bits));
                    if (!labels.isEmpty()) masks.write(NAMES.get(i) + "\t" + String.join(",",labels) + "\n");
                    else warnings.add("No members for " + NAMES.get(i) + ". Its empty mask was omitted.");
                }
            }
        }
    }

    private static void build(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var pin = input(opts,"input");
        Policy policy = new Policy(
                choice(opts.get("plof-base"),"--plof-base","hc","vep-high","all"),
                choice(opts.get("mask-five"),"--mask-five","damaging-missense","vep-high","union"),
                decimal(opts.getOrDefault("cadd-cutoff","20"),"CADD PHRED cutoff","1000"),
                decimal(opts.getOrDefault("revel-cutoff","0.5"),"REVEL cutoff","1"),
                choice(opts.getOrDefault("missing-scores","error"),"--missing-scores","error","exclude").equals("exclude"));
        String selected = opts.containsKey("chromosome") ? chrom(opts.get("chromosome")) : null;
        String values = opts.getOrDefault("bins","0.00005,0.005");
        List<BigDecimal> bins = new ArrayList<>();
        for (String text : values.split(",",-1)) {
            BigDecimal bin = decimal(text,"frequency bin","0.5");
            if (bin.signum()==0 || (!bins.isEmpty() && bin.compareTo(bins.get(bins.size()-1))<=0))
                throw new IOException("Use strictly increasing positive --bins fractions up to 0.5");
            bins.add(bin);
        }

        var main = new Bundle("");
        var control = new Bundle("syn-");
        var geneChr = new HashMap<String,String>();
        var loci = new HashMap<String,Locus>();
        var seen = new HashSet<Key>();
        int[] missing = new int[2];
        int skipped = 0;
        boolean preview;
        try (var table = open(pin.path(),"id","gene","chr","position","consequence","plof",
                             "loftee","vep_impact","cadd_phred","revel");
             var annotations = Files.newBufferedWriter(dir.resolve("annotations.txt"));
             var synonymous = Files.newBufferedWriter(dir.resolve("syn-annotations.txt"));
             var audit = VariantScoreAnalysis.output(dir,"membership.tsv","id","gene","chr","position",
                     "category","masks","maf","preview_bins")) {
            preview = table.getHeaderMap().containsKey("maf");
            for (var row : table) {
                String chr = chrom(field(row,"chr"));
                if (selected != null && !selected.equals(chr)) continue;
                String gene = token(row,"gene"), id = token(row,"id");
                var key = new Key(id,gene);
                if (!seen.add(key)) throw new IOException("Resolve duplicate variant/gene pair " + key);
                int position = positive(field(row,"position"),"position");
                var locus = new Locus(chr,position);
                if (!locus.equals(loci.computeIfAbsent(id,k -> locus)))
                    throw new IOException("Resolve conflicting positions for variant " + id);
                if (!chr.equals(geneChr.computeIfAbsent(gene,k -> chr)))
                    throw new IOException("Resolve conflicting chromosomes for gene " + gene);
                int bits = assign(row,policy,missing);
                var names = new ArrayList<String>();
                for (int i=0;i<NAMES.size();i++) if ((bits & (1<<i))!=0) names.add(NAMES.get(i));
                BigDecimal maf = preview ? score(row,"maf","0.5") : null;
                var eligible = new ArrayList<String>();
                if (maf != null) for (BigDecimal bin : bins) if (maf.compareTo(bin)<=0) eligible.add(bin.toString());
                audit.printRecord(id,gene,chr,position,bits==0 ? "NA" : category(bits),
                        names.isEmpty() ? "NONE" : String.join(",",names),maf==null ? "NA" : maf.toString(),
                        maf==null ? "NA" : eligible.isEmpty() ? "NONE" : String.join(",",eligible));
                if (bits == 0) {
                    skipped++;
                    continue;
                }
                boolean syn = bits == 64;
                (syn ? control : main).add(key,position,bits);
                (syn ? synonymous : annotations).write(id + "\t" + gene + "\t" + category(bits) + "\n");
            }
        }
        if (seen.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Supply annotations for the requested chromosome");
        if (main.sets.isEmpty() && control.sets.isEmpty())
            throw new VariantScoreAnalysis.Unavailable("Supply at least one variant eligible for a selected or control mask");
        main.write(dir,geneChr,warnings);
        control.write(dir,geneChr,warnings);
        Files.writeString(dir.resolve("aaf-bins.txt"),values + "\n");
        pin.check();
        manifest.put("input_sha256",pin.sha256());
        manifest.put("pairs",seen.size());
        manifest.put("burden_sets",main.sets.size());
        manifest.put("synonymous_sets",control.sets.size());
        manifest.put("bins",values);
        manifest.put("plof_base",policy.base);
        manifest.put("mask_five",policy.fifth);
        manifest.put("cadd_cutoff",policy.cadd.toString());
        manifest.put("revel_cutoff",policy.revel.toString());
        warnings.add("PREPARATION ONLY. Review inferred mask names and selected pLOF and fifth-mask definitions."
                + " Run regenie-tools separately with matching genotypes. No DNAnexus job or association test ran.");
        warnings.add("Confirm tested allele orientation. REGENIE applies AAF bins and singleton rules to genotypes."
                + (preview ? " Supplied MAF previews do not filter these sets." : ""));
        if (skipped>0) warnings.add(skipped + " variant/gene pairs had no selected annotation. Check membership.tsv.");
        if (main.sets.isEmpty()) warnings.add("Only synonymous controls were available. No burden files were produced.");
        if (control.sets.isEmpty()) warnings.add("No synonymous controls. Supply synonymous variants for separate testing.");
        if (missing[0]>0) warnings.add(missing[0] + " missense pairs lacked decisive scores. Their damage status was excluded.");
        if (missing[1]>0) warnings.add(missing[1] + " pLOF pairs lacked LOFTEE calls. They cannot qualify as HC.");
    }
}

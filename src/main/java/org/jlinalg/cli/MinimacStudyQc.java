/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.MichiganImputationNative.*;

/** Read original result files with the exact post-imputation rules used by each paper. */
final class MinimacStudyQc {
    static final String HELP = """
            minimac-tools result-qc --input FILE[.gz] --cohort ipsych-age|bbj1|r022-array --out NEW
              ipsych-age: SNPs with MAF > .01. bbj1: autosomes 1-22, MAF >= .01 and Rsq >= .7.
              r022-array: per-cohort MAF > .01 and R2 > .8. Use intersect-cohorts for joint eligibility.
              Accepts Minimac .info or VCF. bbj1 also accepts the public BBJ association table.
              --chromosome CHR declares the contig for a single-chromosome .info with rsIDs.
              --summary-only true omits the per-site ledger and retained source rows.
            """;
    private static final Pattern POSITION = Pattern.compile("[1-9][0-9]*");
    private static final Pattern AUTOSOME = Pattern.compile("(?:[1-9]|1[0-9]|2[0-2])");
    private static final Set<String> OPTIONS = Set.of("input","cohort","out","chromosome","summary-only");
    private static final List<String> BBJ_FIELDS = List.of("chromosome","base_pair_location","effect_allele",
            "other_allele","effect_allele_frequency","variant_id");
    private MinimacStudyQc() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("Minimac", "result-qc", opts, out, err,
                    (dir, manifest, warnings) -> evaluate(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See minimac-tools result-qc --help.");
            return 2;
        }
    }

    static boolean summaryOnly(Map<String,String> opts) throws IOException {
        return switch (opts.getOrDefault("summary-only","false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("--summary-only expects true or false");
        };
    }

    static Rule result(Rule... rules) {
        var active = Arrays.asList(rules);
        if (active.contains(Rule.UNSUPPORTED)) return Rule.UNSUPPORTED;
        if (active.contains(Rule.FAIL)) return Rule.FAIL;
        return active.contains(Rule.UNASSESSED) ? Rule.UNASSESSED : Rule.PASS;
    }

    static String contig(String raw) throws IOException {
        if (raw == null) return null;
        String name = raw.regionMatches(true,0,"chr",0,3) ? raw.substring(3) : raw;
        if (name.isBlank() || name.equals(".") || name.chars().anyMatch(Character::isWhitespace))
            throw new IOException("Invalid chromosome label '" + raw + "'. Supply a contig name after any chr prefix.");
        return name;
    }

    private static String markerContig(String id) throws IOException {
        int sep = id.indexOf(':');
        if (sep < 1) return null;
        int end = id.indexOf(':',sep+1);
        String position = id.substring(sep+1,end < 0 ? id.length() : end);
        return POSITION.matcher(position).matches() ? contig(id.substring(0,sep)) : null;
    }

    private static Rule scope(String cohort, Site s, String chrom) {
        if (cohort.equals("ipsych-age"))
            return s.key().ref().length()==1 && s.key().alt().length()==1 ? Rule.PASS : Rule.FAIL;
        if (cohort.equals("bbj1")) {
            if (chrom == null) return Rule.UNASSESSED;
            return AUTOSOME.matcher(chrom).matches() ? Rule.PASS : Rule.FAIL;
        }
        return Rule.UNUSED;
    }

    static Rule arrayQuality(Site s) { return minimum(s.r2(), ".8", false); }
    static Rule arrayFrequency(Site s) { return minimum(s.maf(), ".01", false); }

    private static Site bbj(String[] row, Map<String,Integer> col) throws IOException {
        String chromosome = row[col.get("chromosome")], pos = row[col.get("base_pair_location")];
        if (chromosome.isBlank() || !POSITION.matcher(pos).matches()) throw new IOException("Invalid BBJ chromosome or position");
        Key key = new Key(chromosome+":"+pos,row[col.get("other_allele")],row[col.get("effect_allele")]);
        String eaf = row[col.get("effect_allele_frequency")];
        BigDecimal af = decimal(eaf.equals("#NA") || eaf.equals(".") ? "NA" : eaf,"effect_allele_frequency",BigDecimal.ONE,key);
        return new Site(key,"ASSOCIATION",af,minor(af),af == null ? "NA" : "FROM_EFFECT_AF",null,null);
    }

    private static void evaluate(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                 List<String> warnings) throws Exception {
        String cohort = FollowupSupport.required(opts,"cohort");
        if (!Set.of("bbj1","ipsych-age","r022-array").contains(cohort))
            throw new IOException("Choose --cohort bbj1, ipsych-age or r022-array");
        boolean summary = summaryOnly(opts);
        var input = PhmTables.input(opts,"input");
        String declared = contig(opts.get("chromosome"));
        if (opts.containsKey("chromosome") && (declared==null || declared.isBlank() || declared.contains(":")))
            throw new IOException("Expected a single contig for --chromosome");
        var totals = new LinkedHashMap<String,long[]>();
        for (String rule : List.of("allele","scope","frequency","quality","overall"))
            totals.put(rule,new long[Rule.values().length]);
        long rows = 0;
        try (BufferedReader r = IntogenTables.reader(input.path())) {
            String header = r.readLine();
            if (header == null) throw new IOException("Input is empty");
            boolean vcf = header.startsWith("##fileformat=VCFv4.");
            boolean association = !vcf && Arrays.asList(header.split("\t",-1)).containsAll(BBJ_FIELDS);
            if (association && !cohort.equals("bbj1"))
                throw new IOException("Use --cohort bbj1 for the public BBJ association return");
            if ((association || vcf) && declared != null)
                throw new IOException("--chromosome applies only to a single-chromosome .info table");
            String output = vcf ? "retained.vcf" : association ? "retained.associations.tsv" : "retained.info.tsv";
            try (BufferedWriter retained = summary ? null : Files.newBufferedWriter(dir.resolve(output));
                 var sites = summary ? null : VariantScoreAnalysis.output(dir,"sites.tsv","input_row","variant",
                         association ? "other_allele" : "ref",association ? "effect_allele" : "alt","origin",
                         association ? "effect_af" : "alt_af","maf","maf_source","source_r2","allele_rule",
                         "scope_rule","frequency_rule","quality_rule","decision")) {
                while (vcf && header != null && header.startsWith("##")) {
                    if (retained != null) { retained.write(header); retained.newLine(); }
                    header = r.readLine();
                }
                if (header == null) throw new IOException("Missing VCF column header");
                String[] names = header.split("\t",-1);
                Map<String,Integer> col;
                if (association) {
                    col = new HashMap<>();
                    for (int i=0;i<names.length;i++)
                        if (names[i].isBlank() || col.put(names[i],i)!=null) throw new IOException("Empty or duplicate BBJ column");
                } else col = headerColumns(names,vcf);
                if (retained != null) { retained.write(header); retained.newLine(); }
                for (String line; (line=r.readLine())!=null;) {
                    rows++;
                    String[] fields = line.split("\t",-1);
                    if (fields.length!=names.length) throw new IOException("Incorrect column count at data row " + rows);
                    Site s = vcf ? variant(fields) : association ? bbj(fields,col) : legacy(fields,col);
                    String chr = vcf ? contig(fields[0]) : association ? contig(fields[col.get("chromosome")]) : markerContig(s.key().variant());
                    if (declared!=null && chr!=null && !declared.equals(chr))
                        throw new IOException("Declared chromosome disagrees with " + s.key().variant());
                    Rule allele = s.key().supported() ? Rule.PASS : Rule.UNSUPPORTED;
                    Rule eligible = scope(cohort,s,chr==null ? declared : chr);
                    Rule freq = cohort.equals("bbj1") ? minimum(s.maf(),".01",true) : arrayFrequency(s);
                    Rule quality = switch (cohort) {
                        case "bbj1" -> minimum(s.r2(),".7",true);
                        case "r022-array" -> arrayQuality(s);
                        default -> Rule.UNUSED;
                    };
                    Rule verdict = result(allele, eligible, freq, quality);
                    totals.get("allele")[allele.ordinal()]++;
                    totals.get("scope")[eligible.ordinal()]++;
                    totals.get("frequency")[freq.ordinal()]++;
                    totals.get("quality")[quality.ordinal()]++;
                    totals.get("overall")[verdict.ordinal()]++;
                    if (sites != null) sites.printRecord(rows,s.key().variant(),s.key().ref(),s.key().alt(),s.origin(),
                            show(s.af()),show(s.maf()),s.mafSource(),show(s.r2()),allele,eligible,freq,quality,verdict);
                    if (retained != null && verdict==Rule.PASS) { retained.write(line); retained.newLine(); }
                }
            }
            manifest.put("input_format", vcf ? "VCF" : association ? "BBJ association return" : "Minimac .info");
            if (association) warnings.add("The BBJ association file supplies effect-allele frequency but omits per-site Rsq. Use original imputation INFO or VCF to evaluate the quality threshold.");
        }
        try (var output = VariantScoreAnalysis.output(dir,"summary.tsv","criterion","records","pass","fail",
                "unassessed","unsupported","unused")) {
            for (var entry : totals.entrySet()) {
                long[] v = entry.getValue();
                output.printRecord(entry.getKey(),rows,v[Rule.PASS.ordinal()],v[Rule.FAIL.ordinal()],
                        v[Rule.UNASSESSED.ordinal()],v[Rule.UNSUPPORTED.ordinal()],v[Rule.UNUSED.ordinal()]);
            }
        }
        if (rows==0) warnings.add("Input has a header but no variant records. Check the selected cohort and interval.");
        if (totals.get("scope")[Rule.UNASSESSED.ordinal()]>0)
            warnings.add("BBJ1 chromosome eligibility is unknown for some marker IDs. Supply --chromosome for a verified single-chromosome INFO file or use VCF.");
        if (totals.get("overall")[Rule.UNASSESSED.ordinal()]>0)
            warnings.add("Some required site fields are missing. Consult summary.tsv and supply the original site information before treating these records as passing.");
        if (totals.get("allele")[Rule.UNSUPPORTED.ordinal()]>0)
            warnings.add("Some alleles have an unsupported representation. Check the original alleles and their allele-specific fields before reuse.");
        input.check();
        manifest.put("source_sha256",input.sha256());
        manifest.put("cohort",cohort);
        manifest.put("source_rows",rows);
        manifest.put("summary_only",summary);
        if (declared!=null) manifest.put("declared_single_chromosome",declared);
    }
}

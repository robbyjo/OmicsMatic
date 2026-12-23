/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.MetalPooling.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Independent-stratum contrasts, followed by fixed-effect inverse-variance pooling. */
final class MetalContrast {
    private static final String ESTIMATES = "COHORT\tMARKER\tALLELE1\tALLELE2\tSTRAND\tSTRATUM\tEFFECT\tSTDERR";
    private static final String DIFFERENCES = "COHORT\tMARKER\tALLELE1\tALLELE2\tSTRAND\tEFFECT\tSTDERR";
    private final boolean supplied, study;
    private final String first, second;
    private final int tests;
    private final Map<String,Locus> loci = new LinkedHashMap<>();
    private final Map<String,Integer> indices = new HashMap<>();
    private final List<String> cohorts = new ArrayList<>();
    private Boolean allelic;
    private int incomplete, contributed, singletons, empty, reversed, palindromes;

    private record Estimate(double effect, double se, int line, boolean reversed) {}
    private static final class Pair {
        Estimate first, second;
    }
    private record Locus(String id, String alleles, Map<Integer, Pair> pairs) {}

    private MetalContrast(Map<String,String> options) {
        supplied = options.containsKey("differences");
        if (supplied == options.containsKey("estimates"))
            throw new IllegalArgumentException("Choose exactly one of --estimates and --differences");
        study = switch (required(options,"contrast")) {
            case "p107" -> true;
            case "difference" -> false;
            default -> throw new IllegalArgumentException("Choose --contrast p107 or difference");
        };
        if (study) {
            if (options.containsKey("strata") || options.containsKey("tests"))
                throw new IllegalArgumentException("P107 fixes the strata and 29-test correction");
            first = "e43+e44";
            second = "e33";
            tests = 29;
        } else {
            String[] labels = required(options,"strata").split(",",-1);
            if (labels.length != 2 || !valid(labels[0]) || !valid(labels[1])
                    || labels[0].equalsIgnoreCase(labels[1]))
                throw new IllegalArgumentException("Supply two distinct labels in --strata first,second");
            first = labels[0];
            second = labels[1];
            required(options,"tests");
            tests = integer(options,"tests",1,1,Integer.MAX_VALUE);
        }
    }

    static void execute(Map<String,String> options, Path dir, Map<String,Object> metadata,
                        List<String> warnings) throws IOException {
        new MetalContrast(options).run(options,dir,metadata,warnings);
    }

    private static boolean valid(String id) {
        return !id.isBlank() && !id.equals("-") && !id.equals(".") && !id.equalsIgnoreCase("NA")
                && id.chars().noneMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c) || c=='"');
    }

    private String alleles(String a, String b, String strand) throws IOException {
        boolean dna = !a.equals("-") || !b.equals("-");
        if (allelic != null && allelic != dna)
            throw new IOException("Separate allelic and allele-free results");
        allelic = dna;
        if (!dna) {
            if (study || !strand.equals("+")) throw new IOException("Provide P107 alleles or use generic - - + results");
            return "--";
        }
        // Preserve the first reported forward-strand effect allele, including at palindromes.
        MetalNative.orientation(a,b,strand);
        String bases = (a+b).toLowerCase(Locale.ROOT);
        if (strand.equals("-")) bases = ""+other(bases.charAt(0))+other(bases.charAt(1));
        return bases.toUpperCase(Locale.ROOT);
    }

    private void accept(String line, int number) throws IOException {
        String[] f = line.split("\t",-1);
        if (f.length != (supplied ? 7 : 8)) throw new IOException("Wrong tab-separated field count");
        if (!valid(f[0]) || !valid(f[1])) throw new IOException("Supply unambiguous cohort and marker IDs without whitespace");
        int index = indices.computeIfAbsent(f[0].toLowerCase(Locale.ROOT), key -> {
            cohorts.add(f[0]);
            return cohorts.size()-1;
        });
        if (!cohorts.get(index).equals(f[0])) throw new IOException("Cohort case collision for "+f[0]);
        boolean left = supplied || f[5].equals(first);
        if (!left && !f[5].equals(second)) throw new IOException("Expected stratum "+first+" or "+second);
        String bases = alleles(f[2],f[3],f[4]);
        Locus locus = loci.computeIfAbsent(f[1].toLowerCase(Locale.ROOT),
                key -> new Locus(f[1],bases,new LinkedHashMap<>()));
        if (!locus.id.equals(f[1])) throw new IOException("Marker case collision for "+f[1]);
        boolean flip = !bases.equals(locus.alleles);
        if (flip && !(bases.charAt(0)==locus.alleles.charAt(1) && bases.charAt(1)==locus.alleles.charAt(0)))
            throw new IOException("Incompatible forward alleles for "+locus.id+". Verify assembly and STRAND");
        double effect = MetalNative.decimal(f[f.length-2],"EFFECT");
        double se = positive(MetalNative.decimal(f[f.length-1],"STDERR"),"STDERR");
        Pair pair = locus.pairs.computeIfAbsent(index,k -> new Pair());
        if ((left ? pair.first : pair.second) != null)
            throw new IOException("Duplicate estimate for "+f[0]+" / "+locus.id);
        Estimate value = new Estimate(flip ? -effect : effect,se,number,flip);
        if (left) pair.first = value;
        else pair.second = value;
        if (flip) reversed++;
    }

    private void pool(Locus locus, VariantScoreAnalysis.TableWriter audit,
                      VariantScoreAnalysis.TableWriter results) throws IOException {
        String bases = locus.alleles;
        char a = bases.charAt(0), b = bases.charAt(1);
        if (allelic && other(Character.toLowerCase(a))==Character.toLowerCase(b)) palindromes++;
        Marker fit = new Marker(locus.id,bases,false,cohorts.size());
        for (var row : locus.pairs.entrySet()) {
            int i = row.getKey();
            Estimate x = row.getValue().first, y = row.getValue().second;
            String status = supplied ? "SUPPLIED" : x==null ? "MISSING_FIRST" : y==null ? "MISSING_SECOND" : "MATCHED";
            boolean eligible = supplied || (x!=null && y!=null);
            double effect = Double.NaN, error = Double.NaN;
            if (eligible) {
                effect = supplied ? x.effect : finite(x.effect-y.effect,"effect difference");
                error = supplied ? x.se : positive(Math.hypot(x.se,y.se),"difference SE");
                fit.addContrast(i,effect,error);
                contributed++;
            } else incomplete++;
            audit.printRecord(cohorts.get(i),locus.id,a,b,status,
                    x==null ? NA : x.line, y==null ? NA : y.line,
                    x==null ? NA : x.reversed, y==null ? NA : y.reversed,
                    supplied || x==null ? NA : x.effect, supplied || x==null ? NA : x.se,
                    y==null ? NA : y.effect, y==null ? NA : y.se,
                    eligible ? effect : NA, eligible ? error : NA);
        }
        int count = fit.cohorts();
        if (count == 0) { empty++; return; }
        if (count == 1) singletons++;
        int df = count-1;
        double q = fit.correctedQ();
        double i2 = df>0 && q>df ? 100*((q-df)/q) : 0;
        double z = fit.pooledZ(), p = log10P(z), cutoff = 0.05/tests;
        double historic = comparisonLogP(q, df);
        results.printRecord(locus.id,a,b,fit.estimate(),fit.se(),z,p,new String(fit.direction),
                i2,q,df,fit.heterogeneityLogP(),Double.isFinite(historic) ? historic : NA,
                count,tests,cutoff,p < Math.log10(cutoff) ? "YES" : "NO");
    }

    private void run(Map<String,String> options, Path dir, Map<String,Object> meta,
                     List<String> warnings) throws IOException {
        var source = AnalysisFileSupport.input(options,supplied ? "differences" : "estimates");
        int line = 1;
        try (var in = textReader(source.path())) {
            String expected = supplied ? DIFFERENCES : ESTIMATES;
            if (!expected.equals(in.readLine())) throw new IOException("Expected TSV header "+expected);
            for (String row; (row=in.readLine())!=null;) {
                line++;
                try { accept(row,line); }
                catch (IOException e) { throw new IOException("Line "+line+". "+e.getMessage(),e); }
            }
        }
        if (line==1) throw new IOException("No cohort estimates");
        source.check();
        if (!source.sha256().equals(hash(source.path()))) throw new IOException("Contrast input changed while reading");
        source.check();
        try (var order = output(dir,"cohorts.tsv","INDEX","COHORT");
             var audit = output(dir,"contrasts.tsv","COHORT","MARKER","ALLELE1","ALLELE2","STATUS",
                     "FIRST_OR_SUPPLIED_LINE","SECOND_LINE","FIRST_OR_SUPPLIED_FLIPPED","SECOND_FLIPPED",
                     "FIRST_EFFECT","FIRST_SE","SECOND_EFFECT","SECOND_SE","DELTA","SE");
             var pooled = output(dir,"primary.tsv","MarkerName","Allele1","Allele2","Effect","StdErr",
                     "Zscore","log10P","Direction","HetISq","HetChiSq","HetDf","log10HetP","metalLog10HetP",
                     "Cohorts","Tests","Threshold","Pass")) {
            for (int i=0; i<cohorts.size(); i++) order.printRecord(i+1,cohorts.get(i));
            for (Locus locus : loci.values()) pool(locus,audit,pooled);
        }
        if (empty>0) warnings.add("NO_RESULT for "+empty+" markers without a complete cohort pair. Check contrasts.tsv.");
        if (incomplete>0) warnings.add("Excluded "+incomplete+" unmatched rows. Restore both estimates within each cohort or verify the exclusions.");
        if (singletons>0) warnings.add(singletons+" markers have only one contributing cohort. Heterogeneity is uninformative.");
        if (palindromes>0) warnings.add("Verify strand and effect alleles for "+palindromes+" palindromic markers against a trusted map.");
        if (study) warnings.add("P107 requires the combined e43+e44 stratum and e33 on the log odds scale. "
                +"Confirm the 29 planned tests. Check relatedness, especially in FinnGen.");
        warnings.add("Check independent cohorts and consistent build, units and upstream QC. "
                + (supplied ? "Verify supplied cohort differences, direction and standard errors."
                : "The standard error assumes zero covariance between strata. Do not use for overlapping or related samples without review."));
        warnings.add("Check "+first+" minus "+second+" and the effect allele in contrasts.tsv before using primary.tsv. "
                +"Use cohorts.tsv for Direction order. Pass uses strict P < 0.05/"+tests+".");
        meta.put("input_sha256",source.sha256());
        meta.put("profile",options.get("contrast"));
        meta.put("contrast_order",List.of(first,second));
        meta.put("input_kind",supplied ? "cohort differences" : "stratum estimates");
        meta.put("within_cohort_covariance",supplied ? "handled by supplier" : "assumed zero");
        meta.put("pooling","independent inverse-variance fixed effects");
        meta.put("planned_tests",tests);
        meta.put("cohorts",cohorts.size());
        meta.put("input_rows",line-1);
        meta.put("effect_sign_flips",reversed);
        meta.put("unpaired_rows",incomplete);
        meta.put("contributing_contrasts",contributed);
        meta.put("markers_without_estimates",empty);
        meta.put("pooled_markers",loci.size()-empty);
    }
}

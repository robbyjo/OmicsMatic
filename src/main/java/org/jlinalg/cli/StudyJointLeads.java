/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.stats.JointLeadSelection;
import org.jlinalg.stats.JointLeadSelection.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R010 regional model selection, one phenotype and locus per call. */
final class StudyJointLeads {
    private StudyJointLeads() {}
    record Variant(String id, String marker, String allele0, String allele1, double beta, double se, double logP) {
        String dosage() { return id + "@" + allele1; }
    }
    private static final String[] VARIANTS = {"variant_id","marker","allele0","allele1","beta","se","log10p"};
    private static final String[] FITS = {"L","state","variant_id","cs","pip"};

    static void run(Pin pin, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String source = FollowupSupport.required(opts,"source");
        var extra = new HashSet<>(opts.keySet());
        extra.removeAll(Set.of("source","input","out"));
        if (source.equals("r010") || source.equals("filter")) {
            if (!extra.isEmpty()) throw new IOException("Unexpected options for --source " + source + ": " + extra);
            if (source.equals("r010")) StudyJointWorkbook.run(pin,dir,manifest,warnings);
            else filter(pin.path(),dir,warnings);
            return;
        }
        if (!Set.of("scan","models").contains(source)) throw new IOException("Use --source scan, models, filter or r010");
        if (source.equals("scan") && extra.contains("samples")) throw new IOException("Use --source models with --samples");
        if (extra.contains("fits") && !Collections.disjoint(extra,Set.of("rscript","timeout","library")))
            throw new IOException("Provide --fits or an original SuSiE runtime, not both");
        Pin s = source.equals("models") ? input(opts,"samples") : null;
        Pin matrix = input(opts,"ld");
        var variants = variants(pin.path());
        double[][] ld = matrix(matrix.path(),variants,warnings);
        manifest.put("ld_sha256",matrix.sha256());
        manifest.put("variants",variants.size());
        List<String> ids = variants.stream().map(Variant::id).toList();
        Path path = dir.resolve("fits.tsv");
        if (extra.contains("fits")) {
            Pin fits = input(opts,"fits");
            Files.copy(fits.path(),path);
            fits.check();
            if (!FollowupSupport.hash(path).equals(fits.sha256())) throw new IOException("Fit input changed");
            manifest.put("fits_sha256",fits.sha256());
            warnings.add("Supplied SuSiE summaries. Verify the LD, allele order, phenotype and original fit settings.");
        } else StudyJointSusie.fit(dir,variants,ld,opts,manifest,warnings);

        Scan selected = choose(path,dir,ids,ld,warnings);
        matrix.check();
        if (selected == null) {
            fallback(dir,"NO_ELIGIBLE_FIT",warnings);
            return;
        }
        manifest.put("selected_L",selected.effects());
        if (selected.tiedSets() > 0)
            warnings.add("Equal maximum PIPs. The first variant in the original input order enters the model. Check the marker order for final LD.");
        try (var out = output(dir,"leads.tsv","cs","variant_id","dosage_column","pip")) {
            for (var lead : selected.leads().entrySet()) {
                int j = lead.getValue();
                out.printRecord(lead.getKey(),ids.get(j),variants.get(j).dosage(),selected.assignments().get(j).pip());
            }
        }
        if (s != null) {
            manifest.put("samples_sha256",s.sha256());
            StudyJointModels.run(s.path(),dir,variants,selected,ld,warnings);
            s.check();
        } else warnings.add("Lead candidates only. Use --source models with aligned dosages before retaining sets.");
    }

    private static List<Variant> variants(Path path) throws IOException {
        List<Variant> values = new ArrayList<>();
        Set<String> ids = new HashSet<>(), markers = new HashSet<>();
        try (var in = open(path,VARIANTS)) {
            if (!in.getHeaderNames().equals(List.of(VARIANTS))) throw new IOException("Check the variant header and order");
            for (var row : in) {
                String id = field(row,"variant_id"), key = field(row,"marker");
                String a = field(row,"allele0"), b = field(row,"allele1");
                if (!ids.add(id) || !markers.add(key) || !token(id) || !token(key) || !token(a) || !token(b) || a.equals(b))
                    throw new IOException("Require unique variant IDs and markers with distinct alleles at row " + row.getRecordNumber());
                double beta = number(field(row,"beta"),"beta"), se = number(field(row,"se"),"se");
                if (!(se > 0 && Double.isFinite(beta/se))) throw new IOException("Check beta and positive SE for " + id);
                values.add(new Variant(id,key,a,b,beta,se,logP(field(row,"log10p"))));
            }
        }
        if (values.isEmpty()) throw new IOException("No variants for this locus");
        return values;
    }

    private static boolean token(String s) {
        return !s.equals("NA") && !s.equals("variant_id") && s.matches("[^\\s@\"]+");
    }

    static double logP(String s) throws IOException {
        if (s.equals("Inf")) return Double.POSITIVE_INFINITY;
        double value = number(s,"-log10(P)");
        if (value < 0) throw new IOException("Expected nonnegative -log10(P)");
        return value;
    }

    static String display(double x) { return x == Double.POSITIVE_INFINITY ? "Inf" : Double.toString(x); }

    private static double[][] matrix(Path path, List<Variant> vars, List<String> warnings) throws IOException {
        int n = vars.size(), i = 0;
        long replaced = 0, diagonal = 0;
        if (8L*n*n > Runtime.getRuntime().maxMemory()/3)
            throw new IOException("Increase the Java heap for the dense LD matrix or check the region size");
        double[][] ld = new double[n][];
        try (var in = open(path,"variant_id")) {
            var names = new ArrayList<String>();
            names.add("variant_id");
            vars.forEach(v -> names.add(v.id()));
            if (!names.equals(in.getHeaderNames())) throw new IOException("LD columns must follow variant_id order");
            for (var row : in) {
                if (i >= n || !field(row,"variant_id").equals(vars.get(i).id()))
                    throw new IOException("LD rows must follow variant_id order");
                ld[i] = new double[n];
                for (int j = 0; j < n; j++) {
                    String raw = field(row,names.get(j+1));
                    double x = raw.equals("NA") ? 0 : number(raw,"LD");
                    if (i == j) {
                        if (x != 1) diagonal++;
                        x = 1;
                    } else if (raw.equals("NA")) replaced++;
                    if (Math.abs(x)>1 || (j<i && x!=ld[j][i]))
                        throw new IOException("Require symmetric signed correlations in [-1,1] at LD row " + (i+1));
                    ld[i][j] = x;
                }
                i++;
            }
        }
        if (i != n) throw new IOException("Incomplete LD matrix");
        if (replaced + diagonal > 0) warnings.add("Following the R010 script, replaced " + replaced
                + " missing off-diagonal LD entries by zero and reset " + diagonal + " diagonal entries to one. Check the source matrix.");
        return ld;
    }

    private static Scan choose(Path path, Path dir, List<String> ids, double[][] ld, List<String> warnings)
            throws IOException {
        Scan best = null;
        int successful = 0;
        try (var in = open(path,FITS);
             var out = output(dir,"scans.tsv","L","state","sets","max_lead_r2","tied_sets","eligible")) {
            if (!in.getHeaderNames().equals(List.of(FITS))) throw new IOException("Check the fit summary header");
            var it = in.iterator();
            for (int l = 2; l <= 10; l++) {
                List<Assignment> vars = new ArrayList<>();
                String state = null;
                for (String id : ids) {
                    if (!it.hasNext()) throw new IOException("All nine SuSiE runs are required. Incomplete L=" + l);
                    var row = it.next();
                    if (positive(field(row,"L"),"L") != l) throw new IOException("Expected L=" + l + " in sequence");
                    String tag = field(row,"state");
                    if (state == null) state = tag;
                    if (!tag.equals(state)) throw new IOException("Inconsistent fit state for L=" + l);
                    if (state.equals("ERROR")) {
                        for (String k : List.of("variant_id","cs","pip"))
                            if (!field(row,k).equals("NA")) throw new IOException("An ERROR row requires three NA fields");
                        break;
                    }
                    if (!Set.of("OK","NONCONVERGED").contains(state) || !field(row,"variant_id").equals(id))
                        throw new IOException("Check state and variant order for L=" + l + " at " + id);
                    vars.add(new Assignment(Integer.parseInt(field(row,"cs")),number(field(row,"pip"),"pip")));
                }
                if (!"OK".equals(state)) warnings.add("L=" + l + " reported " + state
                        + ". Check fit diagnostics. The study excluded errors and allowed nonconverged fits with sets.");
                if (vars.isEmpty()) {
                    out.printRecord(l,state,"NA","NA","NA",false);
                    continue;
                }
                successful++;
                Scan scan = JointLeadSelection.scan(l,vars,ld);
                out.printRecord(l,state,scan.leads().size(),scan.maxR2(),scan.tiedSets(),scan.eligible());
                if (scan.eligible()) best = scan;
            }
            if (it.hasNext()) throw new IOException("Unexpected rows after L=10");
        }
        if (successful == 0) {
            Path log = dir.resolve("runtime.log");
            throw new IOException("All nine SuSiE runs failed. Check the runtime, LD and variant inputs. "
                    + (Files.isRegularFile(log) ? diagnostic(log) : "Inspect the saved fit errors."));
        }
        return best;
    }

    static void fallback(Path dir, String reason, List<String> warnings) throws IOException {
        warnings.add("WAKEFIELD_REQUIRED. " + reason + ". Skip the unavailable study fallback and obtain the original function_wakefield.R.");
        try (var out = output(dir,"summary.tsv","status","reason")) {
            out.printRecord("WAKEFIELD_REQUIRED",reason);
        }
    }

    private static void filter(Path path, Path dir, List<String> warnings) throws IOException {
        Set<String> seen = new HashSet<>();
        String[] cols = {"variant_id","beta","log10p","joint_beta","joint_p"};
        try (var in = open(path,cols);
             var out = output(dir,"decisions.tsv","variant_id","marginal","joint","direction","magnitude","keep")) {
            if (!in.getHeaderNames().equals(List.of(cols))) throw new IOException("Check the pre-refit filter header");
            for (var row : in) {
                String id = field(row,"variant_id");
                if (!token(id) || !seen.add(id)) throw new IOException("Expected one row per distinct lead variant");
                var d = JointLeadSelection.select(number(field(row,"beta"),"beta"),logP(field(row,"log10p")),
                        number(field(row,"joint_beta"),"joint_beta"),number(field(row,"joint_p"),"joint_p"));
                out.printRecord(id,d.marginal(),d.joint(),d.direction(),d.magnitude(),d.keep());
            }
        }
        if (seen.isEmpty()) throw new IOException("No candidate leads");
        warnings.add("Use initial joint statistics with raw joint P. Do not use refitted coefficients to infer original selection.");
    }
}

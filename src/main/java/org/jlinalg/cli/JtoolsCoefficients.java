/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Match exact coefficient names first, then group display labels and compute Wald intervals. */
final class JtoolsCoefficients {
    private JtoolsCoefficients() {}

    private record Coefficient(String estimate, String se) {}
    private static final CSVFormat FORMAT = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
            .setIgnoreEmptyLines(false).get();

    private static String text(String value, String name) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply a nonblank "+name+" without padding or control characters");
        return value;
    }

    private static Map<String,Coefficient> read(Map<String,String> opts, Map<String,Object> manifest)
            throws IOException {
        var input = input(opts,"input");
        var data = new LinkedHashMap<String,Coefficient>();
        String wanted = text(opts.getOrDefault("component","mean"),"component");
        try (var rows = open(input.path(),FORMAT,"term","estimate","se")) {
            boolean named = rows.getHeaderNames().contains("component");
            if (!named && opts.containsKey("component"))
                throw new IOException("Add a component column or omit --component");
            for (var row : rows) {
                if (named && !field(row,"component").equals(wanted)) continue;
                String term = text(field(row,"term"),"term");
                var value = new Coefficient(row.get("estimate"),row.get("se"));
                if (data.putIfAbsent(term,value)!=null)
                    throw new IOException("Duplicate coefficient "+term+". Supply one model and component");
            }
        }
        input.check();
        if (data.isEmpty()) throw new IOException("No coefficients found. Check the component and term names");
        manifest.put("input_sha256",input.sha256());
        manifest.put("component_terms",data.size());
        return data;
    }

    private static Map<String,String> selection(Map<String,String> opts, Map<String,Coefficient> data,
                                               Map<String,Object> manifest) throws IOException {
        var keep = new LinkedHashMap<String,String>();
        if (opts.containsKey("terms")) {
            if (opts.containsKey("omit")) throw new IOException("Choose --terms or --omit");
            var file = input(opts,"terms");
            try (var rows = open(file.path(),FORMAT,"term","label")) {
                for (var row : rows) {
                    String term = text(field(row,"term"),"term");
                    if (keep.putIfAbsent(term,text(field(row,"label"),"label"))!=null)
                        throw new IOException("Repeated term in --terms. Only display labels can repeat");
                }
            }
            file.check();
            manifest.put("terms_sha256",file.sha256());
        } else {
            var omit = new HashSet<String>();
            for (String s : opts.getOrDefault("omit","(Intercept),Intercept").split(",",-1))
                omit.add(text(s,"omitted term"));
            for (String term : data.keySet()) if (!omit.contains(term)) keep.put(term,term);
        }
        return keep;
    }

    private static Map<String,String> profile(Map<String,String> opts, Map<String,Coefficient> data,
                                              List<String> warnings) throws IOException {
        String kind = opts.get("profile"), view = opts.getOrDefault("view","range");
        if (!Set.of("wgs","ffpe").contains(kind) || !Set.of("main","range","full").contains(view)
                || !Collections.disjoint(opts.keySet(),List.of("omit","terms","level","exp","component")))
            throw new IOException("Use --profile wgs|ffpe with --view range|main|full and no generic options");
        var keep = new LinkedHashMap<String,String>();
        if (kind.equals("wgs")) {
            keep.put("SampleTypeGland","Type=Gland");
            keep.put("TissueAdenoma","Tissue=Adenoma");
            keep.put("EscapeWeak","Potential escape");
            keep.put("EscapeYes","Escape");
        } else {
            keep.put("SampleTypenode","Type=Node");
            keep.put("SampleTypeinvasive","Type=Invasive");
        }
        keep.put("Purity","Purity");
        for (String term : keep.keySet()) if (!data.containsKey(term))
            throw new IOException("Missing "+term+". Verify profile, factor coding and reference levels");
        if (view.equals("full")) {
            keep.clear();
            for (String term : data.keySet())
                if (!term.equals("(Intercept)") && !term.equals("(phi)")) keep.put(term,term);
        } else if (view.equals("range")) {
            String min = null, max = null;
            double low = Double.POSITIVE_INFINITY, high = Double.NEGATIVE_INFINITY;
            int patients = 0;
            for (var entry : data.entrySet()) {
                String term = entry.getKey();
                if (!term.startsWith("Patient=") || term.length()==8) continue;
                double x = number(entry.getValue().estimate(),term);
                if (x < low) { low = x; min = term; }
                if (x > high) { high = x; max = term; }
                patients++;
            }
            if (patients==0) throw new IOException("Range requires Patient=... terms. Check coding or choose --view main");
            keep.put(min,"Patient (min/max)");
            keep.put(max,"Patient (min/max)");
            if (min.equals(max)) warnings.add("The extrema coincide. Only the first matching coefficient is shown.");
            warnings.add("Extrema use the fitted nonreference patient terms, with ties resolved in file order. "
                    +"Check plot.tsv for the chosen IDs. Individual intervals do not adjust for selection.");
        }
        warnings.add("P137 uses the logit mean model. Read coefficients on the link scale. Check excluded rows "
                +"and reference levels in the original fit before interpreting the plot.");
        return keep;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        boolean paper = opts.containsKey("profile");
        if (!paper && opts.containsKey("view")) throw new IOException("--view requires --profile");
        double level = FollowupSupport.number(opts,"level",.95);
        if (!(level > 0 && level < 1)) throw new IOException("Use a confidence level between zero and one");
        boolean exp = FollowupSupport.bool(opts,"exp",false);
        var data = read(opts,manifest);
        var keep = paper ? profile(opts,data,warnings) : selection(opts,data,manifest);
        if (keep.isEmpty()) throw new IOException("No coefficients selected. Check your term list");
        var order = new LinkedHashMap<String,Integer>();
        for (String name : keep.values()) order.putIfAbsent(name,order.size());
        double critical = jdistlib.Normal.quantile((1-level)/2,0,1,false,false);
        var points = new ArrayList<JtoolsPlot.Point>();
        try (var plot = VariantScoreAnalysis.output(dir,"plot.tsv","term","label","y","estimate","se","lower","upper")) {
            for (var entry : keep.entrySet()) {
                String term = entry.getKey(), label = entry.getValue();
                Coefficient coef = data.get(term);
                if (coef==null) throw new IOException("Term "+term+" absent. Check names and selected component");
                double estimate = number(coef.estimate(),"estimate for "+term);
                double se = number(coef.se(),"standard error for "+term);
                if (se<=0) throw new IOException("Use a positive standard error for "+term);
                double lo = estimate-critical*se, hi = estimate+critical*se;
                if (exp) {
                    lo = Math.exp(lo);
                    hi = Math.exp(hi);
                    estimate = Math.exp(estimate);
                }
                if (!(Double.isFinite(lo) && Double.isFinite(hi) && hi>estimate && estimate>lo)
                        || (exp && lo<=0))
                    throw new IOException("Interval exceeds numeric precision for "+term+". Check units or turn off exponentiation");
                plot.printRecord(term,label,order.size()-order.get(label),estimate,se,lo,hi);
                points.add(new JtoolsPlot.Point(label,term,estimate,lo,hi));
            }
        }
        if (exp) warnings.add("Estimates and limits are exponentiated. The se column remains on the fitted scale.");
        String title = text(opts.getOrDefault("title",paper
                ? (opts.get("profile").equals("wgs") ? "FF-WGS" : "FFPE-PS")+" mean model"
                : "Regression coefficients"),"plot title");
        JtoolsPlot.write(dir.resolve("plot.svg"),title,points,level,exp);
        manifest.put("interval_method","normal Wald");
        manifest.put("confidence_level",level);
        manifest.put("selected_terms",points.size());
        manifest.put("display_rows",order.size());
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P128 cohort filters and R type-7 visit-level cutpoints. */
final class StudyVisits {
    private StudyVisits() {}
    record Summary(int visits, int participants, int basis, double median) {}
    private record Visit(long row, String id, double age, double prs, double score, String sex,
                         String ancestry, String[] covariates) {}

    private static double quantile(double[] sorted, double p) {
        double k = 1 + (sorted.length-1)*p;
        int lo = (int) Math.floor(k)-1;
        double t = k - (lo+1);
        if (t==0 || sorted[lo]==sorted[lo+1]) return sorted[lo];
        return (1-t)*sorted[lo] + t*sorted[lo+1];
    }

    static Summary prepare(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                           List<String> warnings, boolean paper, boolean prepareOnly) throws IOException {
        var pin = input(opts,"input");
        int basis = paper ? 5 : 4;
        var covars = new ArrayList<>(List.of("education","apoe2dos","apoe4dos"));
        for (int i=1;i<=10;i++) covars.add("pc_"+i);
        var fields = new ArrayList<>(List.of("id","age","prs","score","sex"));
        if (paper) fields.add("ancestry");
        fields.addAll(covars);
        var candidates = new ArrayList<Visit>();
        var ages = new HashMap<String,Set<Double>>();
        var people = new TreeMap<String,Integer>();
        var rows = new ArrayList<Visit>();
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
        long total = 0;
        try (var table = open(pin.path(),format,fields.toArray(String[]::new));
             var dropped = output(dir,"excluded.tsv","row","id","reason")) {
            for (var record : table) {
                total++;
                if (!record.isConsistent()) throw new IOException("Inconsistent columns at row "+total);
                String id = record.get("id");
                var missing = new ArrayList<String>();
                for (String key : fields) {
                    String x = record.get(key);
                    if (x.isBlank() || x.equals("NA") || x.equals("NaN")) missing.add(key);
                    else if (!x.equals(x.strip()) || x.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Remove padding or control characters from "+key+" at row "+total);
                }
                if (!missing.isEmpty()) {
                    dropped.printRecord(total,id,"missing "+String.join(",",missing));
                    continue;
                }
                double age = number(record.get("age"),"age");
                if (age<60 || age>80) {
                    dropped.printRecord(total,id,"age outside 60-80");
                    continue;
                }
                // Keep the original numeric notation. R distinguishes integers from doubles
                // when choosing the typical covariate values used by ggeffects.
                String[] cov = new String[covars.size()];
                for (int j=0;j<cov.length;j++) {
                    cov[j] = record.get(covars.get(j));
                    number(cov[j],covars.get(j));
                }
                var v = new Visit(total,id,age,number(record.get("prs"),"prs"),number(record.get("score"),"score"),
                        record.get("sex"),paper ? record.get("ancestry") : "",cov);
                ages.computeIfAbsent(id,k -> new HashSet<>()).add(age);
                candidates.add(v);
            }
            var person = new HashMap<String,Visit>();
            for (var v : candidates) {
                if (ages.get(v.id).size()<2) {
                    dropped.printRecord(v.row,v.id,"fewer than two distinct eligible ages");
                    continue;
                }
                var first = person.putIfAbsent(v.id,v);
                if (first!=null && (first.prs!=v.prs || !first.sex.equals(v.sex)
                        || !first.ancestry.equals(v.ancestry)))
                    throw new IOException("Inconsistent PRS, sex or ancestry within participant at row "+v.row);
                people.put(v.id,0);
                rows.add(v);
            }
        }
        pin.check();
        if (rows.isEmpty()) throw new IOException("Need complete repeated visits at distinct ages from 60 to 80");
        if (total>rows.size()) warnings.add("Excluded "+(total-rows.size())+" visits. Inspect excluded.tsv.");
        int key = 0;
        for (var entry : people.entrySet()) entry.setValue(++key);
        double median = quantile(rows.stream().mapToDouble(Visit::age).sorted().toArray(),.5);
        double[] prs = rows.stream().mapToDouble(Visit::prs).sorted().toArray();
        double p10 = quantile(prs,.1), p50 = quantile(prs,.5), p90 = quantile(prs,.9);
        if (!(prs[0]<p10 && p10<p50 && p50<p90 && p90<prs[prs.length-1]))
            throw new IOException("Nonunique PRS cutpoints. Check ties and cohort size before grouping.");
        var support = new TreeMap<Integer,TreeSet<Double>>();
        var header = new ArrayList<>(List.of("IDs","age_centered","prs_qtile","score","sex"));
        if (paper) header.add("ancestry");
        header.addAll(covars);
        try (var visits = output(dir,"visits.tsv","row","id","age","age_centered","prs","prs_qtile","score");
             var data = prepareOnly ? null : output(dir,"model-input.tsv",header.toArray(String[]::new))) {
            for (var v : rows) {
                int group = v.prs<=p10 ? 1 : v.prs<=p50 ? 2 : v.prs<=p90 ? 3 : 4;
                support.computeIfAbsent(group,k -> new TreeSet<>()).add(v.age);
                visits.printRecord(v.row,v.id,v.age,v.age-median,v.prs,"Q"+group,v.score);
                if (data!=null) {
                    var record = new ArrayList<Object>();
                    record.add(String.format(Locale.ROOT,"I%010d",people.get(v.id)));
                    record.add(v.age-median);
                    record.add("Q"+group);
                    record.add(v.score);
                    record.add(v.sex);
                    if (paper) record.add(v.ancestry);
                    Collections.addAll(record,v.covariates);
                    data.printRecord(record.toArray());
                }
            }
        }
        for (int g=1;g<=4;g++) {
            var observed = support.get(g);
            if (observed==null || observed.size()<basis)
                throw new IOException("Need at least "+basis+" distinct eligible ages in PRS group Q"+g);
            if (observed.first()>60 || observed.last()<80)
                warnings.add("Predictions outside observed ages "+observed.first()+" to "+observed.last()
                        +" in Q"+g+" are extrapolations.");
        }
        try (var design = output(dir,"design.tsv","profile","visits","participants","median_age",
                "p10","p50","p90","basis","ancestry")) {
            design.printRecord(opts.get("profile"),rows.size(),people.size(),median,p10,p50,p90,basis,paper);
        }
        manifest.put("input_sha256",pin.sha256());
        manifest.put("excluded_rows",total-rows.size());
        manifest.put("eligible_visits",rows.size());
        manifest.put("participants",people.size());
        manifest.put("profile",opts.get("profile"));
        manifest.put("basis",basis);
        manifest.put("median_age",median);
        manifest.put("prs_cuts",List.of(p10,p50,p90));
        return new Summary(rows.size(),people.size(),basis,median);
    }
}

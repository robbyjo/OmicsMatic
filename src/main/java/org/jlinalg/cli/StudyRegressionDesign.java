/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class StudyRegressionDesign {
    private StudyRegressionDesign() {}

    record Spec(String response, List<String> terms, List<String> factors, Map<String,String> references,
                String extremes, String profile) {
        String source(String term) {
            return profile.equals("ffpe") && term.equals("Patient") ? "PatientEPICC" : term;
        }
    }
    record Observation(long row, String id, String outcome, Map<String,String> fields) {}
    record Column(String name, String term, String level) {}
    record Matrix(List<Observation> rows, List<Column> columns, double[][] x) {}

    private static List<String> names(String value) throws IOException {
        var names = List.of(value.split(",",-1));
        if (new HashSet<>(names).size() != names.size()
                || names.stream().anyMatch(s -> s.isBlank() || !s.equals(s.strip()) || s.equals("(Intercept)")))
            throw new IOException("Use unique nonempty names separated by commas. Do not list an intercept");
        return names;
    }

    static Spec specification(Map<String,String> opts) throws IOException {
        if (opts.containsKey("profile")) {
            if (!Collections.disjoint(opts.keySet(), List.of("response","terms","factors","references","extremes")))
                throw new IOException("Use --profile alone or specify a custom model");
            return switch (opts.get("profile")) {
                case "wgs" -> new Spec("PropBurden",List.of("SampleType","Tissue","Patient","Escape","Purity"),
                        List.of("SampleType","Tissue","Patient","Escape"),
                        Map.of("SampleType","Bulk","Tissue","Cancer","Patient","=C531","Escape","No"),"Patient","wgs");
                case "ffpe" -> new Spec("PropBurden",List.of("SampleType","Patient","Purity"),
                        List.of("SampleType","Patient"),Map.of("SampleType","superficial","Patient","=C531"),"Patient","ffpe");
                default -> throw new IOException("Use --profile wgs or ffpe");
            };
        }
        String response = FollowupSupport.required(opts,"response");
        List<String> terms = names(FollowupSupport.required(opts,"terms"));
        List<String> factors = opts.containsKey("factors") ? names(opts.get("factors")) : List.of();
        if (terms.contains(response) || !terms.containsAll(factors))
            throw new IOException("Keep the outcome out of --terms and include all --factors there");
        var refs = new LinkedHashMap<String,String>();
        if (opts.containsKey("references")) {
            for (String item : opts.get("references").split(",",-1)) {
                int p = item.indexOf('=');
                if (p < 1 || p == item.length()-1 || !factors.contains(item.substring(0,p))
                        || refs.put(item.substring(0,p),item.substring(p+1)) != null)
                    throw new IOException("Use --references factor=level once per named factor");
            }
        }
        String extremes = opts.get("extremes");
        if (extremes != null && !factors.contains(extremes))
            throw new IOException("--extremes requires a named factor");
        return new Spec(response,terms,factors,refs,extremes,"custom");
    }

    static List<Observation> read(Spec spec, Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        var pin = input(opts,"input");
        var data = new ArrayList<Observation>();
        var ids = new HashSet<String>();
        var fields = new ArrayList<>(spec.terms);
        fields.add(spec.response);
        String[] required = fields.stream().map(spec::source).toArray(String[]::new);
        int dropped = 0;
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
        try (var table = open(pin.path(),format,required);
             var exclusions = output(dir,"excluded.tsv","row","id","missing_fields")) {
            String id = opts.get("id");
            if (id == null && !spec.profile.equals("custom") && table.getHeaderNames().contains("Sample")) id = "Sample";
            if (id != null && (!table.getHeaderNames().contains(id) || fields.contains(id)))
                throw new IOException("Supply a distinct --id column present in the input");
            for (var row : table) {
                long index = row.getRecordNumber();
                if (!row.isConsistent()) throw new IOException("Inconsistent fields at row " + index);
                String key = id == null ? Long.toString(index) : field(row,id);
                if (!ids.add(key) || missing(key) || !key.strip().equals(key))
                    throw new IOException("Use unique unpadded IDs. Check row " + index);
                var values = new HashMap<String,String>();
                var missing = new ArrayList<String>();
                for (String term : fields) {
                    String value = row.get(spec.source(term));
                    if (missing(value)) { missing.add(spec.source(term)); continue; }
                    if (!value.strip().equals(value)) throw new IOException("Padded " + term + " at row " + index);
                    if (!spec.profile.equals("custom") && term.equals("Patient")) value = "=" + value;
                    values.put(term,value);
                }
                if (!missing.isEmpty()) {
                    exclusions.printRecord(index,key,String.join(",",missing));
                    dropped++;
                } else data.add(new Observation(index,key,values.remove(spec.response),values));
            }
        }
        pin.check();
        if (data.isEmpty()) throw new IOException("No complete rows. Check outcome and predictors");
        if (dropped != 0) warnings.add("Excluded " + dropped + " rows with missing model fields. Review excluded.tsv before interpretation.");
        manifest.put("input_sha256",pin.sha256());
        manifest.put("complete_rows",data.size());
        manifest.put("excluded_rows",dropped);
        manifest.put("response",spec.response);
        manifest.put("profile",spec.profile);
        manifest.put("terms",spec.terms);
        return data;
    }

    private static boolean missing(String s) {
        return s.isBlank() || s.equals("NA") || s.equals("NaN");
    }

    static Matrix design(Spec spec, List<Observation> rows, Path dir) throws IOException {
        return design(spec,rows,dir,true);
    }

    static Matrix design(Spec spec, List<Observation> rows, Path dir, boolean intercept) throws IOException {
        // Always test rank with a constant. For ordered outcomes the cut points absorb it.
        List<Column> columns = new ArrayList<>();
        columns.add(new Column("(Intercept)","(Intercept)",""));
        Map<String,String> refs = new HashMap<>();
        for (String term : spec.terms) {
            if (!spec.factors.contains(term)) {
                columns.add(new Column(term,term,""));
                continue;
            }
            var levels = new TreeSet<String>();
            for (Observation row : rows) levels.add(row.fields.get(term));
            if (levels.size() < 2) throw new IOException("Factor " + term + " needs at least two observed levels");
            String ref = spec.references.getOrDefault(term,levels.first());
            if (!levels.remove(ref)) throw new IOException("Missing reference " + term + "=" + ref + " among complete rows");
            refs.put(term,ref);
            for (String level : levels) columns.add(new Column(term+level,term,level));
        }
        if (columns.size() >= rows.size()) throw new IOException("Insufficient observations for the requested model");
        var names = new HashSet<String>();
        double[][] x = new double[rows.size()][columns.size()];
        try (var table = output(dir,"design.tsv","column","term","source","level","reference")) {
            for (int j = 0; j < columns.size(); j++) {
                Column c = columns.get(j);
                if (!names.add(c.name)) throw new IOException("Ambiguous coefficient " + c.name + ". Rename overlapping terms or levels");
                if (intercept || j>0)
                    table.printRecord(intercept ? j+1 : j,c.name,spec.source(c.term),c.level,refs.getOrDefault(c.term,""));
                for (int i = 0; i < x.length; i++) {
                    Observation r = rows.get(i);
                    String s = r.fields.get(c.term);
                    x[i][j] = j==0 ? 1 : c.level.isEmpty() ? number(s,c.term+" at row "+r.row)
                            : c.level.equals(s) ? 1 : 0;
                }
            }
        }
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(x,false));
        if (svd.getRank() != columns.size() || !Double.isFinite(svd.getConditionNumber()))
            throw new IOException("Rank-deficient model. Remove redundant predictors or check factor combinations");
        if (!intercept) {
            columns.remove(0);
            for (int i=0; i<x.length; i++) x[i] = Arrays.copyOfRange(x[i],1,x[i].length);
        }
        return new Matrix(rows,columns,x);
    }
}

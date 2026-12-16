/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** A repeated-measures contrast and an equal-patient sensitivity on the same measured features. */
final class GeoMxPatientContrast {
    static final String HELP = """
            geomxtools patient-contrast --counts FILE[.gz] --metadata FILE[.gz] --out NEW
              --numerator NAME --denominator NAME [--stratum-column NAME]
              [--sample-column SampleID] [--patient-column PatientID] [--group-column Group]
              [--transform identity|log2|log2p1]
            Supply feature rows and uniquely named segment columns. Metadata joins by segment ID.
            Per stratum, fit a Gaussian patient random intercept with a two-group fixed effect by REML.
            The contrast is numerator minus denominator. Other groups are excluded. Missing expression
            (blank, NA, NaN) is omitted within each feature. The sensitivity weights patients equally
            and reports the range after deleting one patient at a time. See contrasts.tsv and WARNINGS.md.
            """;
    private static final Set<String> OPTIONS = Set.of("counts","metadata","out","sample-column",
            "patient-column","group-column","stratum-column","transform","numerator","denominator");
    private record Segment(String patient, String stratum, int group) {}
    private record Column(int index, Segment segment) {}
    private GeoMxPatientContrast() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("geomxtools", "patient-contrast", options, out, err,
                    (dir, manifest, warnings) -> analyze(options, dir, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See geomxtools patient-contrast --help.");
            return 2;
        }
    }

    private static String id(String value) throws IOException {
        if (value == null || value.isBlank() || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Empty identifier or embedded control character");
        return value;
    }

    private static Map<String,Segment> metadata(Path path, Map<String,String> o,
                                                String numerator, String denominator) throws IOException {
        String sample = o.getOrDefault("sample-column","SampleID"), patient = o.getOrDefault("patient-column","PatientID");
        String group = o.getOrDefault("group-column","Group"), stratum = o.get("stratum-column");
        var columns = new ArrayList<>(List.of(sample,patient,group));
        if (stratum != null) columns.add(stratum);
        var segments = new HashMap<String,Segment>();
        var assignments = new HashMap<String,String>();
        try (var table = IntogenTables.open(path,columns)) {
            for (var row : table) {
                if (!row.isConsistent()) throw new IOException("Inconsistent metadata row " + row.getRecordNumber());
                String name = id(row.get(sample)), subject = id(row.get(patient)), label = id(row.get(group));
                String prior = assignments.putIfAbsent(subject, label);
                if (prior != null && !prior.equals(label)) throw new IOException("Patient belongs to multiple groups: " + subject);
                int g = label.equals(numerator) ? 0 : label.equals(denominator) ? 1 : -1;
                var segment = new Segment(subject, stratum == null ? "all" : id(row.get(stratum)), g);
                if (segments.putIfAbsent(name,segment) != null) throw new IOException("Duplicate metadata segment " + name);
            }
        }
        return segments;
    }

    private static double expression(String field, String transform, String feature) throws IOException {
        if (field.isEmpty() || field.equals("NA") || field.equals("NaN")) return Double.NaN;
        double value = FollowupSupport.finite(field,feature);
        double result = switch (transform) {
            case "log2" -> Math.log(value) / Math.log(2);
            case "log2p1" -> Math.log1p(value) / Math.log(2);
            default -> value;
        };
        if (!Double.isFinite(result)) throw new IOException("Undefined " + transform + " expression at " + feature);
        return result;
    }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path counts = Path.of(FollowupSupport.required(o,"counts")), meta = Path.of(FollowupSupport.required(o,"metadata"));
        String numerator = id(FollowupSupport.required(o,"numerator")), denominator = id(FollowupSupport.required(o,"denominator"));
        if (numerator.equals(denominator)) throw new IOException("Choose two distinct outcome groups");
        String transform = o.getOrDefault("transform","identity");
        if (!Set.of("identity","log2","log2p1").contains(transform)) throw new IOException("Unknown expression transform " + transform);
        Map<String,Segment> segments = metadata(meta,o,numerator,denominator);
        var strata = new LinkedHashMap<String,List<Column>>();
        var statuses = new LinkedHashMap<String,Integer>();
        var features = new HashSet<String>();
        long missing = 0;
        int excluded = 0;
        try (var reader = IntogenTables.reader(counts); var parser = CSVFormat.TDF.parse(reader);
             var output = VariantScoreAnalysis.output(dir,"contrasts.tsv","feature","stratum","numerator","denominator",
                     "segments_numerator","segments_denominator","patients_numerator","patients_denominator","status",
                     "estimate","se","df","p_two_sided","patient_variance","residual_variance",
                     "equal_patient_estimate","leave_one_patient_min","leave_one_patient_max")) {
            var rows = parser.iterator();
            if (!rows.hasNext()) throw new IOException("Empty expression matrix");
            CSVRecord header = rows.next();
            var seen = new HashSet<String>();
            boolean[] included = new boolean[2];
            for (int i = 1; i < header.size(); i++) {
                String name = id(header.get(i));
                if (!seen.add(name)) throw new IOException("Duplicate matrix segment " + name);
                Segment segment = segments.get(name);
                if (segment == null) throw new IOException("Missing metadata for matrix segment " + name);
                if (segment.group() < 0) { excluded++; continue; }
                included[segment.group()] = true;
                strata.computeIfAbsent(segment.stratum(), k -> new ArrayList<>()).add(new Column(i,segment));
            }
            if (!included[0] || !included[1]) throw new IOException("Both requested outcome groups must occur among matrix segments");
            while (rows.hasNext()) {
                var row = rows.next();
                if (row.size() != header.size()) throw new IOException("Wrong field count in matrix row " + row.getRecordNumber());
                String feature = id(row.get(0));
                if (!features.add(feature)) throw new IOException("Duplicate feature " + feature);
                for (var entry : strata.entrySet()) {
                    var subjects = new LinkedHashMap<String,GeoMxPatientModel.Patient>();
                    int[] observations = new int[2], patients = new int[2];
                    for (Column col : entry.getValue()) {
                        double y = expression(row.get(col.index()),transform,feature);
                        if (Double.isNaN(y)) { missing++; continue; }
                        var segment = col.segment();
                        subjects.computeIfAbsent(segment.patient(), k -> new GeoMxPatientModel.Patient(segment.group())).add(y);
                        observations[segment.group()]++;
                    }
                    var data = List.copyOf(subjects.values());
                    for (var patient : data) patients[patient.group]++;
                    var fit = GeoMxPatientModel.fit(data);
                    var sensitivity = GeoMxPatientModel.sensitivity(data);
                    statuses.merge(fit.status(),1,Integer::sum);
                    output.printRecord(feature,entry.getKey(),numerator,denominator,observations[0],observations[1],
                            patients[0],patients[1],fit.status(),number(fit.effect()),number(fit.se()),number(fit.df()),
                            number(fit.p()),number(fit.patientVariance()),number(fit.residualVariance()),
                            number(sensitivity.balanced()),number(sensitivity.minimum()),number(sensitivity.maximum()));
                }
            }
        }
        if (features.isEmpty()) throw new IOException("No expression features");
        manifest.put("counts_sha256",FollowupSupport.hash(counts));
        manifest.put("metadata_sha256",FollowupSupport.hash(meta));
        manifest.put("transform",transform);
        manifest.put("contrast",List.of(numerator,denominator));
        manifest.put("features",features.size());
        manifest.put("strata",strata.keySet());
        manifest.put("excluded_other_group_segments",excluded);
        manifest.put("missing_expression_values",missing);
        manifest.put("fit_status_counts",statuses);
        if (missing > 0) warnings.add("WARNING. " + missing + " missing gene-segment values were omitted. Check the per-feature sample and patient counts.");
        if (statuses.containsKey("boundary-zero-patient-variance"))
            warnings.add("WARNING. " + statuses.get("boundary-zero-patient-variance") + " fits estimated zero patient variance. Review the equal-patient and leave-one-patient results alongside these fits.");
        if (statuses.keySet().stream().anyMatch(s -> !s.equals("ok") && !s.equals("boundary-zero-patient-variance")))
            warnings.add("WARNING. Some mixed models were undefined. Inspect status in contrasts.tsv for missing replication, constant measurements or numerical failures.");
    }

    private static String number(double value) { return Double.isFinite(value) ? Double.toString(value) : "NA"; }
}

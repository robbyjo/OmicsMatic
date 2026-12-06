/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Read the original APC classification and JAG1 truth-set worksheets as retrospective observations. */
final class LovdStudies {
    private LovdStudies() { }

    private static final String NONSTRUCTURAL = "b_non-structural";
    private static final String PILOT = "Classification (based on algorithm and pilot study)";
    private static final String FOLLOWUP = "Final_classification (based on clinical request and targeted literature search)";

    @FunctionalInterface
    private interface DataRow { void accept(int number, Map<String,String> row) throws IOException; }

    /** Load only named columns, keeping the workbook's physical row number and sparse cells. */
    private static void table(DeepRipeWorkbook book, String sheet, String first, List<String> columns, DataRow visitor)
            throws IOException {
        Map<String,Integer> indices = new LinkedHashMap<>();
        book.rows(sheet, (number, values) -> {
            if (values.stream().allMatch(String::isBlank)) return;
            if (indices.isEmpty()) {
                if (values.isEmpty() || !values.get(0).equals(first)) return; // title and notes
                for (String col : columns) {
                    int i = values.indexOf(col);
                    if (i < 0 || values.lastIndexOf(col) != i) throw new IOException("Missing or repeated column " + col + " in " + sheet);
                    indices.put(col, i);
                }
                return;
            }
            Map<String,String> data = new LinkedHashMap<>();
            indices.forEach((key, i) -> data.put(key, i < values.size() ? values.get(i) : ""));
            visitor.accept(number, data);
        });
        if (indices.isEmpty()) throw new IOException("Missing header in worksheet " + sheet);
    }

    /** Source text is preserved in one field even when a workbook cell contains a literal line break. */
    private static void row(BufferedWriter out, Object... fields) throws IOException {
        for (int i = 0; i < fields.length; i++) {
            if (i > 0) out.write('\t');
            out.write(String.valueOf(fields[i]).replace("\\","\\\\").replace("\t","\\t").replace("\r","\\r").replace("\n","\\n"));
        }
        out.write('\n');
    }

    static String group(String raw) {
        String label = raw.split(":", 2)[0].strip().toLowerCase(Locale.ROOT);
        return switch (label) {
            case "benign", "likely benign" -> "B/LB";
            case "pathogenic", "likely pathogenic" -> "P/LP";
            // One published follow-up assertion drops the second 'c' in "significance".
            case "uncertain significance", "uncertain signifiance" -> "VUS";
            default -> "unknown";
        };
    }

    private record Transition(String scope, String comparison, String from, String to) { }

    static Map<String,Object> apc(Path workbook, Path out) throws IOException {
        Map<Transition,Integer> transitions = new LinkedHashMap<>();
        Map<String,Integer> origins = new LinkedHashMap<>();
        Map<String,Integer> counts = new LinkedHashMap<>();
        try (var source = new DeepRipeWorkbook(workbook);
             var variants = Files.newBufferedWriter(out.resolve("apc-variants.tsv"))) {
            row(variants, "sheet","source_row","hgvsc","hgvsp","database","database_id","prior_source","prior_group",
                "algorithm_source","algorithm_group","followup_override_source","followup_group","followup_basis","combining_criteria");
            for (String sheet : List.of("a_structural",NONSTRUCTURAL)) {
                boolean nonstructural = sheet.equals(NONSTRUCTURAL);
                String initial = nonstructural ? PILOT : "Final_classification";
                var cols = new ArrayList<>(List.of("HGVSc","HGVSp","Database","Database_ID","Prior_classification","Combining_criteria",initial));
                if (nonstructural) cols.add(FOLLOWUP);
                table(source,sheet,"HGVSc",cols,(number,data) -> {
                    String prior = data.get("Prior_classification"), algorithm = data.get(initial);
                    String override = nonstructural ? data.get(FOLLOWUP) : "";
                    String origin = data.get("Database"), a = group(prior), b = group(algorithm);
                    String c = override.isBlank() ? b : group(override);
                    String basis = override.isBlank() ? "carry_algorithm" : "reported_override";
                    origins.merge(origin,1,Integer::sum);
                    counts.merge(sheet,1,Integer::sum);
                    if (!override.isBlank()) counts.merge("reported_overrides",1,Integer::sum);
                    if (a.equals("unknown") || b.equals("unknown") || c.equals("unknown")) counts.merge("unknown_groups",1,Integer::sum);
                    List<String> scopes = new ArrayList<>(List.of("union"));
                    Set<String> sources = new HashSet<>(Arrays.asList(origin.split(",\\s*",-1)));
                    if (sources.contains("ClinVar")) scopes.add("ClinVar");
                    if (sources.contains("InSiGHT LOVD")) scopes.add("InSiGHT LOVD");
                    for (String scope : scopes) {
                        transitions.merge(new Transition(scope,"prior_to_algorithm",a,b),1,Integer::sum);
                        transitions.merge(new Transition(scope,"prior_to_followup",a,c),1,Integer::sum);
                        transitions.merge(new Transition(scope,"algorithm_to_followup",b,c),1,Integer::sum);
                    }
                    row(variants,sheet,number,data.get("HGVSc"),data.get("HGVSp"),origin,data.get("Database_ID"),prior,a,
                        algorithm,b,override,c,basis,data.get("Combining_criteria"));
                });
            }
        }
        try (var file=Files.newBufferedWriter(out.resolve("apc-transitions.tsv"))) {
            row(file,"scope","comparison","from_group","to_group","rows");
            for (var entry : transitions.entrySet()) {
                var t=entry.getKey();
                row(file,t.scope(),t.comparison(),t.from(),t.to(),entry.getValue());
            }
        }
        try (var file=Files.newBufferedWriter(out.resolve("apc-sources.tsv"))) {
            row(file,"source_label","rows");
            for (var e : origins.entrySet()) row(file,e.getKey(),e.getValue());
        }
        Map<String,Object> result=new LinkedHashMap<>();
        result.put("worksheet_counts",counts);
        result.put("database_labels",origins);
        result.put("warnings", List.of("The two database memberships overlap. A dual-source row carries the single database ID and prior assertion printed by the authors.",
            "Column Q gives the paper's initial algorithm/pilot stage. When a manual assertion is available, the follow-up group uses that assertion. Unrecognized classifications remain unknown."));
        return result;
    }

    private record Allele(String chrom, long pos, String ref, String alt) {
        static Allele parse(String chrom,String pos,String ref,String alt) throws IOException {
            try {
                long p=Long.parseLong(pos);
                if (p<1 || chrom.isBlank() || ref.isBlank() || alt.isBlank()) throw new IllegalArgumentException();
                return new Allele(chrom,p,ref,alt);
            } catch (IllegalArgumentException invalid) {
                throw new IOException("Invalid chromosome, position or missing allele: "+chrom+" "+pos+" "+ref+" "+alt);
            }
        }
    }
    private record Truth(String sheet,int row,Allele allele,String protein,String kind,String source,String note,String label) { }
    private record Joined(String label,String source,String status,String function) { }

    static Map<String,Object> jag1(Path truth, Path assay, Path out) throws IOException {
        List<Truth> observations = new ArrayList<>();
        Set<Allele> wanted = new HashSet<>();
        try (var book=new DeepRipeWorkbook(truth)) {
            for (String group : List.of("Benign","Pathogenic")) {
                String sheet=group+" Variant Truth Set";
                String coordinate=group.equals("Benign") ? "chr20_pos" : "chr20 pos";
                String protein=group.equals("Benign") ? "Protein variant" : "Protein Variant";
                table(book,sheet,coordinate,List.of(coordinate,"ref_allele","alt_allele",protein,"Type","Source","Note"),(n,d) -> {
                    var key=Allele.parse("chr20",d.get(coordinate),d.get("ref_allele"),d.get("alt_allele"));
                    wanted.add(key);
                    observations.add(new Truth(sheet,n,key,d.get(protein),d.get("Type"),d.get("Source"),d.get("Note"),group));
                });
            }
        }
        Map<Allele,Map<String,String>> assays=new HashMap<>();
        int[] scanned={0};
        try (var book=new DeepRipeWorkbook(assay)) {
            table(book,"Membrane Expression Scores","variant",List.of("variant","Chr","pos","Ref_Allele","Alt_Allele",
                "meanAcrossReps","stdAcrossReps","lowerConfidenceInterval","upperConfidenceInterval","Category","Function Consequence"),(n,d) -> {
                    scanned[0]++;
                    var key=Allele.parse(d.get("Chr"),d.get("pos"),d.get("Ref_Allele"),d.get("Alt_Allele"));
                    if (wanted.contains(key) && assays.putIfAbsent(key,d)!=null) throw new IOException("Ambiguous assay records for "+key);
                });
        }
        Map<Joined,Integer> groups=new LinkedHashMap<>();
        int matched=0;
        try (var file=Files.newBufferedWriter(out.resolve("jag1-truth.tsv"))) {
            row(file,"truth_sheet","source_row","truth_class","source","chrom","position","ref","alt","protein","type","note","status",
                "assay_variant","mean_across_reps","sd_across_reps","ci_lower","ci_upper","assay_truth_code","assay_function_code","assay_function");
            for (Truth t : observations) {
                var a=t.allele();
                var data=assays.get(a);
                String status=data==null ? "unmatched" : "matched";
                if (data==null) data=Map.of(); else matched++;
                String code=data.getOrDefault("Function Consequence","");
                String function=switch(code) { case "-2"->"abnormal";case "-1"->"likely_abnormal";case "0"->"normal";default->"unknown"; };
                groups.merge(new Joined(t.label(),t.source(),status,function),1,Integer::sum);
                row(file,t.sheet(),t.row(),t.label(),t.source(),a.chrom(),a.pos(),a.ref(),a.alt(),t.protein(),t.kind(),t.note(),status,
                    data.getOrDefault("variant",""),data.getOrDefault("meanAcrossReps",""),data.getOrDefault("stdAcrossReps",""),
                    data.getOrDefault("lowerConfidenceInterval",""),data.getOrDefault("upperConfidenceInterval",""),data.getOrDefault("Category",""),code,function);
            }
        }
        try (var file=Files.newBufferedWriter(out.resolve("jag1-sources.tsv"))) {
            row(file,"truth_class","source","status","assay_function","rows");
            for (var e : groups.entrySet()) { var k=e.getKey();row(file,k.label(),k.source(),k.status(),k.function(),e.getValue()); }
        }
        return Map.of("truth_rows",observations.size(),"assay_rows",scanned[0],"matched_truth_rows",matched,
            "unmatched_truth_rows",observations.size()-matched,"warnings",List.of("The original JAG1 truth table supplies LOVD as a source label without a LOVD accession. The join uses the published chromosome, position, reference and alternate allele. Membrane-expression categories describe assay outcomes."));
    }
}

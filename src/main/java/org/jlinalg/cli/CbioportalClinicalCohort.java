/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class CbioportalClinicalCohort {
    static final Set<String> OPTIONS = Set.of("study-dir","columns","group-by","filters","samples","mutation-profile","min-mutations","out");
    static final String HELP = """
            cbioportal clinical-cohort --study-dir RETRIEVED --out NEW
              [--columns sample.SAMPLE_TYPE,patient.SEX] [--group-by sample.SAMPLE_TYPE]
              [--samples TSV] [--filters TSV]   samples TSV has sample_id.
              Filters table has field, operator, value. All filters must pass. Operators:
              eq, ne, one-of (pipe-separated values), gt, ge, lt, le, missing, present.
              [--mutation-profile mutations --min-mutations 2] counts rows of the complete MAF.
              Writes cohort.tsv, groups.tsv and counts.tsv. Each group has distinct patient counts.
            """;
    private CbioportalClinicalCohort() {}

    private record Field(String level,String attribute) {
        static Field parse(String spec) throws IOException {
            int sep=spec.indexOf('.');
            if (sep<1 || sep==spec.length()-1 || !Set.of("sample","patient").contains(spec.substring(0,sep)))
                throw new IOException("Expected sample.FIELD or patient.FIELD, found "+spec);
            return new Field(spec.substring(0,sep),spec.substring(sep+1));
        }
        String label() { return level+"."+attribute; }
    }

    private record Rule(Field field,String operator,String target,Set<String> choices,double number) {
        static Rule from(String name,String operator,String target) throws IOException {
            Field field=Field.parse(name);
            if (!Set.of("eq","ne","one-of","gt","ge","lt","le","missing","present").contains(operator))
                throw new IOException("Unknown filter operator: "+operator);
            Set<String> choices=operator.equals("one-of") ? new HashSet<>(List.of(target.split("\\|",-1))) : Set.of();
            double threshold=Set.of("gt","ge","lt","le").contains(operator) ? finite(target,field) : 0;
            return new Rule(field,operator,target,choices,threshold);
        }
        boolean matches(String raw) throws IOException {
            boolean missing=CbioportalStudyInput.missing(raw);
            if (operator.equals("missing")) return missing;
            if (operator.equals("present")) return !missing;
            if (missing) return false;
            return switch (operator) {
                case "eq" -> raw.equals(target);
                case "ne" -> !raw.equals(target);
                case "one-of" -> choices.contains(raw);
                case "gt" -> finite(raw,field)>number;
                case "ge" -> finite(raw,field)>=number;
                case "lt" -> finite(raw,field)<number;
                case "le" -> finite(raw,field)<=number;
                default -> throw new AssertionError(operator);
            };
        }
        private static double finite(String raw,Field field) throws IOException {
            double value=IntogenTables.numeric(raw);
            if (!Double.isFinite(value)) throw new IOException("Expected finite numeric value for "+field.label()+": "+raw);
            return value;
        }
    }

    private static List<Field> fields(String value) throws IOException {
        if (value==null) return List.of();
        var result=new ArrayList<Field>();
        for (String name:value.split(",",-1)) {
            var field=Field.parse(name.strip());
            if (result.contains(field)) throw new IOException("Repeated field "+name);
            result.add(field);
        }
        return result;
    }

    private static Map<String,Map<Field,String>> clinical(Path file, String level, Set<Field> requested,
                                                           Map<String,String> sampleMap) throws IOException {
        List<Field> selected=requested.stream().filter(f->f.level.equals(level)).toList();
        var result=new HashMap<String,Map<Field,String>>();
        if (selected.isEmpty()) return result;
        String key=level.equals("sample")?"SAMPLE_ID":"PATIENT_ID";
        var required=new LinkedHashSet<>(List.of(key));
        if (level.equals("sample")) required.add("PATIENT_ID");
        selected.forEach(f->required.add(f.attribute));
        try (var rows=IntogenTables.open(file,required)) {
            for (var row:rows) {
                String id=CbioportalStudyInput.id(row,key);
                if (level.equals("sample") && !CbioportalStudyInput.id(row,"PATIENT_ID").equals(sampleMap.get(id)))
                    throw new IOException("Sample/patient mismatch between clinical table and samples.tsv: "+id);
                var values=new HashMap<Field,String>();
                for (Field f:selected) values.put(f,row.get(f.attribute));
                if (result.putIfAbsent(id,values)!=null) throw new IOException("Duplicate clinical "+key+": "+id);
            }
        }
        return result;
    }

    private static final class Count {
        int samples;
        final Set<String> patients=new HashSet<>();
        void add(String patient) { samples++; patients.add(patient); }
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path study=Path.of(FollowupSupport.required(opts,"study-dir"));
        Map<String,String> mapping=CbioportalStudyInput.samplePatients(study);
        Set<String> selected=CbioportalStudyInput.selectedSamples(mapping,opts.get("samples"));
        String mutationProfile=opts.get("mutation-profile");
        int minMutations=Integer.parseInt(opts.getOrDefault("min-mutations","0"));
        if (minMutations<0 || (opts.containsKey("min-mutations") && mutationProfile==null))
            throw new IOException("Use a nonnegative minimum and a complete --mutation-profile.");
        Map<String,Integer> mutations=mutationProfile==null?Map.of():
            CbioportalMutationRows.read(study,mutationProfile,mapping.keySet(),manifest);
        List<Field> groups=fields(opts.get("group-by"));
        var displayed=new LinkedHashSet<>(fields(opts.get("columns")));
        displayed.addAll(groups);
        var requested=new LinkedHashSet<>(displayed);
        var rules=new ArrayList<Rule>();
        if (opts.containsKey("filters")) {
            Path path=Path.of(opts.get("filters"));
            try (var rows=IntogenTables.open(path,List.of("field","operator","value"))) {
                for (var row:rows) {
                    if (!row.isConsistent()) throw new IOException("Invalid filter row "+row.getRecordNumber());
                    Rule rule=Rule.from(row.get("field"),row.get("operator"),row.get("value"));
                    requested.add(rule.field);
                    rules.add(rule);
                }
            }
            manifest.put("filter_file_sha256",FollowupSupport.hash(path));
        }
        Path sampleFile=study.resolve("clinical-samples.tsv");
        Path patientFile=study.resolve("clinical-patients.tsv");
        var sample=clinical(sampleFile,"sample",requested,mapping);
        var patient=clinical(patientFile,"patient",requested,mapping);
        var counts=new LinkedHashMap<List<String>,Count>();
        Count total=new Count();
        var header=new ArrayList<>(List.of("sample_id","patient_id"));
        if (mutationProfile!=null) header.add("mutation_rows");
        displayed.forEach(f->header.add(f.label()));
        try (var table=VariantScoreAnalysis.output(dir,"cohort.tsv",header.toArray(String[]::new))) {
            for (String id:selected) {
                int mutationRows=mutations.getOrDefault(id,0);
                if (mutationRows<minMutations) continue;
                String person=mapping.get(id);
                var values=new HashMap<>(sample.getOrDefault(id,Map.of()));
                values.putAll(patient.getOrDefault(person,Map.of()));
                boolean passes=true;
                for (Rule rule:rules) if (!rule.matches(values.getOrDefault(rule.field,""))) { passes=false; break; }
                if (!passes) continue;
                var row=new ArrayList<>(List.of(id,person));
                if (mutationProfile!=null) row.add(Integer.toString(mutationRows));
                displayed.forEach(f->row.add(values.getOrDefault(f,"")));
                table.printRecord(row.toArray());
                List<String> group=groups.stream().map(f->values.getOrDefault(f,"")).toList();
                counts.computeIfAbsent(group,k->new Count()).add(person);
                total.add(person);
            }
        }
        var groupHeader=new ArrayList<String>();
        groups.forEach(f->groupHeader.add(f.label()));
        groupHeader.addAll(List.of("samples","patients"));
        try (var table=VariantScoreAnalysis.output(dir,"groups.tsv",groupHeader.toArray(String[]::new));
             var overall=VariantScoreAnalysis.output(dir,"counts.tsv","available_samples","selected_samples","matched_samples","matched_patients")) {
            for (var entry:counts.entrySet()) {
                var row=new ArrayList<Object>(entry.getKey());
                row.add(entry.getValue().samples);
                row.add(entry.getValue().patients.size());
                table.printRecord(row.toArray());
            }
            overall.printRecord(mapping.size(),selected.size(),total.samples,total.patients.size());
        }
        if (total.samples==0) warnings.add("No samples matched. Review cohort IDs, attribute values and filters.");
        manifest.put("sample_mapping_sha256",FollowupSupport.hash(study.resolve("samples.tsv")));
        if (opts.containsKey("samples")) manifest.put("sample_selection_sha256",FollowupSupport.hash(Path.of(opts.get("samples"))));
        if (requested.stream().anyMatch(f->f.level.equals("sample"))) manifest.put("sample_clinical_sha256",FollowupSupport.hash(sampleFile));
        if (requested.stream().anyMatch(f->f.level.equals("patient"))) manifest.put("patient_clinical_sha256",FollowupSupport.hash(patientFile));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class CbioportalMutationFrequency {
    static final Set<String> OPTIONS=Set.of("study-dir","profile","genes","profiled-samples","coverage","exclude-classes","out");
    static final String HELP="""
            cbioportal mutation-frequency --study-dir RETRIEVED --profile mutations --genes SYMBOL[,SYMBOL]
              (--profiled-samples TSV | --coverage TSV) [--exclude-classes Silent,Intron] --out NEW
              Supply confirmed profiled sample IDs in sample_id, or gene-specific coverage in sample_id,gene.
              Counts distinct mutated samples and patients and retains the numbers of supporting MAF rows.
            """;
    private CbioportalMutationFrequency() {}
    private static class Counts {
        final Set<String> covered=new HashSet<>(),mutated=new HashSet<>();
        int events,excluded,uncovered;
    }
    private static Set<String> items(String raw) throws IOException {
        var terms=new LinkedHashSet<String>();
        for (String s:raw.split(",",-1)) if (s.isBlank() || !terms.add(s.strip()))
            throw new IOException("Use a list of distinct nonempty identifiers.");
        return terms;
    }
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path study=Path.of(FollowupSupport.required(opts,"study-dir"));
        String id=FollowupSupport.required(opts,"profile");
        Set<String> genes=items(FollowupSupport.required(opts,"genes"));
        var classes=opts.containsKey("exclude-classes")?items(opts.get("exclude-classes")):Set.<String>of();
        if (opts.containsKey("coverage")==opts.containsKey("profiled-samples"))
            throw new IOException("Supply exactly one confirmed gene-profiled sample set using --coverage or --profiled-samples");
        var mapping=CbioportalStudyInput.samplePatients(study);
        var counts=new LinkedHashMap<String,Counts>();
        genes.forEach(g->counts.put(g,new Counts()));
        Path denominator;
        if (opts.containsKey("coverage")) {
            denominator=Path.of(opts.get("coverage"));
            try (var rows=IntogenTables.open(denominator,List.of("sample_id","gene"))) {
                for (var row:rows) {
                    String sample=CbioportalStudyInput.id(row,"sample_id"),gene=CbioportalStudyInput.id(row,"gene");
                    if (!mapping.containsKey(sample)) throw new IOException("Unknown coverage sample "+sample);
                    Counts c=counts.get(gene);
                    if (c!=null && !c.covered.add(sample)) throw new IOException("Repeated coverage entry: "+sample+", "+gene);
                }
            }
        } else {
            denominator=Path.of(opts.get("profiled-samples"));
            var selected=CbioportalStudyInput.selectedSamples(mapping,denominator.toString());
            counts.values().forEach(c->c.covered.addAll(selected));
        }
        var profile=CbioportalMutationRows.profile(study,id);
        if (profile.total()!=profile.written()) {
            var requested=new HashSet<String>();
            try (var rows=IntogenTables.open(study.resolve("gene-matches.tsv"),List.of("stable_id","requested_gene"))) {
                for (var row:rows) if (row.get("stable_id").equals(id)) requested.add(row.get("requested_gene"));
            }
            if (!requested.containsAll(genes)) throw new IOException("Filtered MAF lacks one or more requested genes. Retrieve the genes or the complete profile.");
        }
        var required=new ArrayList<>(List.of("Tumor_Sample_Barcode","Hugo_Symbol"));
        if (!classes.isEmpty()) required.add("Variant_Classification");
        long n=0;
        try (var rows=IntogenTables.open(profile.file(),required)) {
            for (var row:rows) {
                n++;
                String sample=CbioportalStudyInput.id(row,"Tumor_Sample_Barcode");
                if (!mapping.containsKey(sample)) throw new IOException("Unknown mutation sample "+sample);
                Counts c=counts.get(row.get("Hugo_Symbol"));
                if (c==null) continue;
                if (!classes.isEmpty() && classes.contains(row.get("Variant_Classification"))) { c.excluded++;continue; }
                if (!c.covered.contains(sample)) { c.uncovered++;continue; }
                c.events++;
                c.mutated.add(sample);
            }
        }
        if (n!=profile.written()) throw new IOException("Mutation table differs from its recorded row count. Restore or retrieve the profile.");
        try (var table=VariantScoreAnalysis.output(dir,"frequencies.tsv","gene","profiled_samples","mutated_samples","sample_fraction",
                 "profiled_patients","mutated_patients","patient_fraction","included_maf_rows","excluded_class_rows","rows_outside_denominator")) {
            for (var e:counts.entrySet()) {
                Counts c=e.getValue();
                long patients=c.covered.stream().map(mapping::get).distinct().count();
                long affected=c.mutated.stream().map(mapping::get).distinct().count();
                table.printRecord(e.getKey(),c.covered.size(),c.mutated.size(),fraction(c.mutated.size(),c.covered.size()),
                    patients,affected,fraction(affected,patients),c.events,c.excluded,c.uncovered);
                if (patients==0) warnings.add("No profiled patients supplied for "+e.getKey()+". Verify the coverage file.");
                if (c.uncovered>0) warnings.add(c.uncovered+" mutation rows for "+e.getKey()+" lie outside the supplied denominator. Check cohort and assay membership.");
            }
        }
        manifest.put("coverage_sha256",FollowupSupport.hash(denominator));
        manifest.put("sample_mapping_sha256",FollowupSupport.hash(study.resolve("samples.tsv")));
        manifest.put("mutation_profile_sha256",FollowupSupport.hash(profile.file()));
    }
    private static String fraction(long count,long total) {
        return total==0?"NA":Double.toString((double)count/total);
    }
}

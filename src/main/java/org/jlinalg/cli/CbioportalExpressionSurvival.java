/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.survival.CoxLikelihoodException;

final class CbioportalExpressionSurvival {
    static final Set<String> OPTIONS=Set.of("study-dir","assays","gene","entrez","outcomes","outcome-id",
        "time","event","samples","quantile","cutpoint-population","at-cutoff","confidence","out");
    static final String HELP="""
            cbioportal expression-survival --study-dir RETRIEVED --assays TSV --gene SYMBOL --out NEW
              [--entrez ID] [--outcomes TSV] [--outcome-id patient|sample] [--samples TSV]
              [--time OS_MONTHS --event OS_STATUS] [--quantile 0.25 --confidence 0.95]
              [--cutpoint-population assayed|selected|eligible] [--at-cutoff low|high|exclude]
              Assays TSV: assay, profile, most-preferred first. Use separate expression profiles.
              Outcomes default to clinical-patients.tsv. Supply the time origin for the intended endpoint.
              Calculates separate R type-7 quantiles before choosing one assay per sample.
              Writes cutoffs, assignments, curves, log-rank and high-vs-low Cox results.
            """;
    private CbioportalExpressionSurvival() {}
    private record Chosen(String assay,double value,double cutoff,int available) {}
    private static double quantile(double[] sorted,double probability) {
        double h=(sorted.length-1)*probability;
        int lo=(int)Math.floor(h),hi=(int)Math.ceil(h);
        if (lo==hi) return sorted[lo];
        return (1-(h-lo))*sorted[lo]+(h-lo)*sorted[hi];
    }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path study=Path.of(FollowupSupport.required(opts,"study-dir"));
        Path assayFile=Path.of(FollowupSupport.required(opts,"assays"));
        String gene=opts.get("gene"),entrez=opts.get("entrez");
        if ((gene==null && entrez==null) || "".equals(gene) || "".equals(entrez))
            throw new IOException("Supply a gene symbol or Entrez gene ID");
        String population=opts.getOrDefault("cutpoint-population","assayed");
        String tie=opts.getOrDefault("at-cutoff","low");
        double q=Double.parseDouble(opts.getOrDefault("quantile","0.25"));
        if (!(q>0 && q<1) || !Set.of("assayed","selected","eligible").contains(population) ||
            !Set.of("low","high","exclude").contains(tie)) throw new IOException("Invalid quantile, cutpoint population or tie option");
        double conf=Double.parseDouble(opts.getOrDefault("confidence","0.95"));
        if (!(conf>0 && conf<1)) throw new IOException("Use confidence in (0,1)");
        String level=opts.getOrDefault("outcome-id","patient");
        if (!Set.of("sample","patient").contains(level)) throw new IOException("Use outcome-id patient or sample");
        boolean patientLevel=level.equals("patient");
        Path outcomes=opts.containsKey("outcomes") ? Path.of(opts.get("outcomes")) :
            study.resolve(patientLevel?"clinical-patients.tsv":"clinical-samples.tsv");
        var cases=CbioportalExpressionInput.outcomes(outcomes,patientLevel?"PATIENT_ID":"SAMPLE_ID",
            opts.getOrDefault("time","OS_MONTHS"),opts.getOrDefault("event","OS_STATUS"));
        var ids=CbioportalStudyInput.samplePatients(study);
        var selected=CbioportalStudyInput.selectedSamples(ids,opts.get("samples"));
        var assays=CbioportalExpressionInput.assays(study,assayFile,gene,entrez,ids.keySet(),manifest);
        var eligible=new LinkedHashSet<String>();
        for (String id:selected) if (cases.containsKey(patientLevel?ids.get(id):id)) eligible.add(id);
        Set<String> pool=switch (population) {case "assayed" -> ids.keySet(); case "selected" -> selected; default -> eligible;};
        var preference=new HashMap<String,Chosen>();
        try (var output=VariantScoreAnalysis.output(dir,"cutoffs.tsv","assay","profile","population","profile_n","cutpoint_n","quantile","cutoff")) {
            for (var assay:assays) {
                double[] ref=assay.values().entrySet().stream().filter(x->pool.contains(x.getKey()))
                    .mapToDouble(Map.Entry::getValue).sorted().toArray();
                if (ref.length==0) {
                    warnings.add("No measured samples in cutoff population for "+assay.name()+". Review assay and cohort IDs.");
                    output.printRecord(assay.name(),assay.profile(),population,assay.values().size(),0,q,"NA");
                    continue;
                }
                double cutoff=quantile(ref,q);
                output.printRecord(assay.name(),assay.profile(),population,assay.values().size(),ref.length,q,cutoff);
                for (var e:assay.values().entrySet()) if (eligible.contains(e.getKey())) {
                    var old=preference.get(e.getKey());
                    preference.put(e.getKey(),old==null?new Chosen(assay.name(),e.getValue(),cutoff,1)
                        :new Chosen(old.assay,old.value,old.cutoff,old.available+1));
                }
            }
        }
        var used=new HashSet<String>();
        var subjects=new ArrayList<RSurvivalNative.Subject>();
        var design=new ArrayList<double[]>();
        int tiedExcluded=0;
        try (var assigned=VariantScoreAnalysis.output(dir,"assignments.tsv","sample_id","patient_id","assay","assays_available","expression","cutoff","group","time","event")) {
            for (String id:eligible) {
                var measurement=preference.get(id);
                if (measurement==null) continue;
                String group=measurement.value<measurement.cutoff?"low":measurement.value>measurement.cutoff?"high":tie;
                String patient=ids.get(id);
                var y=cases.get(patientLevel?patient:id);
                assigned.printRecord(id,patient,measurement.assay,measurement.available,measurement.value,measurement.cutoff,group,y.time(),y.event()?1:0);
                if (group.equals("exclude")) {tiedExcluded++; continue;}
                if (!used.add(patient)) throw new IOException("Multiple eligible samples for patient "+patient+
                    ". Select one independent observation per patient with --samples and rerun.");
                subjects.add(new RSurvivalNative.Subject(y.time(),y.event(),group,"all"));
                design.add(new double[]{group.equals("high")?1:0});
            }
        }
        int incomplete=selected.size()-eligible.size(), unavailable=eligible.size()-preference.size();
        try (var counts=VariantScoreAnalysis.output(dir,"cohort-counts.tsv","study_samples","selected","incomplete_outcome","no_measurement","cutoff_ties_excluded","analyzed")) {
            counts.printRecord(ids.size(),selected.size(),incomplete,unavailable,tiedExcluded,subjects.size());
        }
        if (incomplete+unavailable+tiedExcluded>0) warnings.add("Excluded "+incomplete+" samples with absent/incomplete outcomes, "+
            unavailable+" without a selected measurement and "+tiedExcluded+" at the cutoff. Review cohort-counts.tsv.");
        manifest.put("sample_mapping_sha256",FollowupSupport.hash(study.resolve("samples.tsv")));
        manifest.put("outcome_sha256",FollowupSupport.hash(outcomes));
        if (opts.containsKey("samples")) manifest.put("selection_sha256",FollowupSupport.hash(Path.of(opts.get("samples"))));
        if (subjects.isEmpty()) { warnings.add("No analyzable observations. Review the endpoint and sample IDs.");return; }
        var fixed=RSurvivalNative.timefix(subjects);
        RSurvivalNative.km(dir,fixed,opts);
        if (fixed.stream().map(RSurvivalNative.Subject::group).distinct().count()<2 || fixed.stream().noneMatch(RSurvivalNative.Subject::event)) {
            warnings.add("Comparative survival statistics require two populated groups and observed events. Inspect cutoffs.tsv and medians.tsv.");
            return;
        }
        RSurvivalNative.writeLogrank(dir,fixed,0);
        try {
            RSurvivalNative.cox(dir,fixed,design,List.of("high_vs_low"),opts);
        } catch (CoxLikelihoodException ex) {
            warnings.add("Cox hazard ratio unavailable: "+ex.getMessage()+". Review the group-specific event and risk sets in curve.tsv.");
        }
    }
}

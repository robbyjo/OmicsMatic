/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;

/** Complete group/mask membership and count admission, retaining original estimators. */
final class SaigeGeneAudit {
    private SaigeGeneAudit() { }
    record Key(String region,String annotation,double maximumMaf) { }
    record Population(Map<Key,SaigeGeneMasks.Mask> masks, Set<Key> expectedRows,
                      Set<String> cauchyRegions, long unmatched, long members) {
        Population { masks=Collections.unmodifiableMap(new LinkedHashMap<>(masks));
            expectedRows=Set.copyOf(expectedRows); cauchyRegions=Set.copyOf(cauchyRegions); }
    }

    static Map<String,Object> audit(SaigeGeneInputs.Prepared inputs,Path work) throws Exception {
        var data=inputs.structural(); var spec=inputs.spec(); var model=data.model();
        Population population=population(inputs,work);
        Path original=work.resolve("original-gene-results.tsv");
        bounded(original,spec.structural().maxResultBytes());
        String originalHash=FollowupSupport.hash(original);
        verifyMarkerList(population,work.resolve("original-gene-results.tsv.markerList.txt"),spec.structural().maxResultBytes());
        var diagnostics=SaigeSingleAudit.firth(work.resolve("gene.stdout"));
        boolean pcg=model.sparseRatio()&&diagnostics.pcgFailures()>0;
        var expectedColumns=new LinkedHashSet<>(List.of("Region","Group","max_MAF"));
        if(!spec.burden())expectedColumns.add("Pvalue");
        expectedColumns.add("Pvalue_Burden");if(!spec.burden())expectedColumns.add("Pvalue_SKAT");
        expectedColumns.addAll(List.of("BETA_Burden","SE_Burden","MAC"));
        boolean binary=model.trait().equals("binary");
        if(binary)expectedColumns.addAll(List.of("MAC_case","MAC_control"));
        expectedColumns.addAll(List.of("Number_rare","Number_ultra_rare"));
        var seen=new HashSet<Key>();var cauchy=new HashSet<String>();var unreportableRegions=new HashSet<String>();
        long returned=0,unreportable=0,countChecks=0,probabilityChecks=0;
        try(var reader=Files.newBufferedReader(original,StandardCharsets.UTF_8);
            var canonical=Files.newBufferedWriter(work.resolve("gene-associations.tsv"),StandardCharsets.UTF_8);
            var ledger=Files.newBufferedWriter(work.resolve("gene-result-audit.tsv"),StandardCharsets.UTF_8)) {
            String line=SaigeGrmInputs.line(reader,1048576);
            if(line==null)throw new IOException("Original gene output is empty despite exit0");
            String[] header=line.split("\t",-1);var columns=new LinkedHashMap<String,Integer>();
            for(int i=0;i<header.length;i++)if(columns.put(header[i],i)!=null)throw new IOException("Duplicate original gene output column");
            if(!new ArrayList<>(columns.keySet()).equals(new ArrayList<>(expectedColumns)))
                throw new IOException("Original gene output schema differs from the declared trait/test profile");
            canonical.write(line+"\tnative_status\tnative_reason\n");
            ledger.write("Region\tGroup\tmax_MAF\tstatus\treason\n");
            while((line=SaigeGrmInputs.line(reader,1048576))!=null) {
                if(line.isBlank())throw new IOException("Blank original gene output row");
                String[] row=line.split("\t",-1);
                if(row.length!=header.length)throw new IOException("Original gene row width changed");
                String region=row[0],annotation=row[1],label=region+":"+annotation+":"+row[2];
                if(annotation.equals("Cauchy")) {
                    if(!population.cauchyRegions().contains(region)||!cauchy.add(region)||!row[2].equals("NA"))
                        throw new IOException("Unexpected/duplicate original Cauchy summary: "+label);
                    if(population.expectedRows().stream().anyMatch(k->k.region().equals(region)&&!seen.contains(k)))
                        throw new IOException("Original Cauchy summary precedes its complete mask population");
                    for(String name:List.of("BETA_Burden","SE_Burden","MAC","MAC_case","MAC_control","Number_rare","Number_ultra_rare"))
                        if(columns.containsKey(name)&&!row[columns.get(name)].equals("NA"))
                            throw new IOException("Original Cauchy summary must retain literal NA for "+name);
                } else {
                    Key key=new Key(region,annotation,maf(row[2]));
                    var mask=population.masks().get(key);
                    if(mask==null||!population.expectedRows().contains(key)||!seen.add(key))
                        throw new IOException("Unexpected/duplicate original gene mask: "+label);
                    exact(row[columns.get("Number_rare")],mask.rare().size(),label+":Number_rare");
                    exact(row[columns.get("Number_ultra_rare")],mask.ultraRare().size(),label+":Number_ultra_rare");
                    SaigeSingleAudit.rounded(row[columns.get("MAC")],mask.minorCount(),label+":MAC");countChecks+=3;
                    if(binary){SaigeSingleAudit.rounded(row[columns.get("MAC_case")],mask.caseMinorCount(),label+":MAC_case");
                        SaigeSingleAudit.rounded(row[columns.get("MAC_control")],mask.controlMinorCount(),label+":MAC_control");countChecks+=2;}
                }
                String reason=pcg?"original-PCG-nonconvergence-mask-unidentified":"";
                if(annotation.equals("Cauchy")&&unreportableRegions.contains(region))
                    reason=append(reason,"original-Cauchy-summary-includes-unreportable-component");
                for(String name:List.of("Pvalue","Pvalue_Burden","Pvalue_SKAT"))if(columns.containsKey(name)) {
                    try{SaigeSingleAudit.probability(row[columns.get(name)]);probabilityChecks++;}
                    catch(IOException invalid){reason=append(reason,"missing-nonfinite-zero-or-invalid-original-"+name);}
                }
                if(!annotation.equals("Cauchy")) {
                    double beta=numeric(row[columns.get("BETA_Burden")]),se=numeric(row[columns.get("SE_Burden")]);
                    if(!Double.isFinite(beta)||!Double.isFinite(se)||se<=0)
                        reason=append(reason,"nonfinite-or-nonpositive-original-effect-uncertainty");
                }
                boolean reportable=reason.isEmpty();
                if(!reportable) {
                    if(!spec.structural().retainUnreportable())throw new IOException("Unreportable original gene row "+label+": "+reason);
                    unreportable++;
                    unreportableRegions.add(region);
                    for(String name:List.of("Pvalue","Pvalue_Burden","Pvalue_SKAT","BETA_Burden","SE_Burden"))
                        if(columns.containsKey(name))row[columns.get(name)]="";
                }
                String status=reportable?"reportable-with-source-estimator-review":"unreportable";
                canonical.write(String.join("\t",row)+"\t"+status+"\t"+reason+"\n");
                ledger.write(region+"\t"+annotation+"\t"+row[2]+"\t"+status+"\t"+reason+"\n");returned++;
            }
        }
        if(returned==0||!seen.equals(population.expectedRows())||!cauchy.equals(population.cauchyRegions()))
            throw new IOException("Original gene population is empty or incomplete; review gene-mask-ledger.tsv. No missing row is treated as a negative association");
        if(!originalHash.equals(FollowupSupport.hash(original)))throw new IOException("Original gene output changed during native audit");
        inputs.verify();var report=new LinkedHashMap<String,Object>();
        report.put("operation","gene");report.put("status","completed-with-review-warnings");
        report.put("trait_type",model.trait());report.put("test",spec.burden()?"burden":"skato");
        report.put("complete_original_groups",inputs.groups().groups().size());report.put("declared_masks",population.masks().size());
        report.put("returned_masks",seen.size());report.put("returned_Cauchy_summaries",cauchy.size());
        report.put("returned_rows",returned);report.put("unreportable_rows_statistics_withheld",unreportable);
        report.put("reportable_rows",returned-unreportable);report.put("native_count_fields_checked",countChecks);
        report.put("positive_decimal_probability_fields_checked",probabilityChecks);
        report.put("unmatched_original_member_occurrences",population.unmatched());
        report.put("matched_original_member_occurrences",population.members());
        report.put("original_PCG_nonconvergence_messages",diagnostics.pcgFailures());
        report.put("source_genotype_samples",data.sourceSamples());report.put("model_samples",model.ids().size());
        report.put("extra_genotyped_samples_not_analyzed",data.sourceSamples()-model.ids().size());
        report.put("complete_expected_result_population",true);
        report.put("independent_native_scope","Whole literal group/mask population, source-ordered membership, post-imputation gene QC, rare/ultra-rare split, original weighted per-participant MAX collapse, burden selection and printed counts. Probability tokens are positive decimal range checks, not an independent estimator validation. SKAT/SKAT-O/Cauchy/SPA/PCG and fitted effects remain upstream.");
        report.put("auxiliary_single_variant_results","Original singleAssoc.txt is retained as an unadmitted diagnostic artifact; this gene audit does not qualify it as a single-variant result");
        for(String file:List.of("original-gene-results.tsv","original-gene-results.tsv.markerList.txt","gene-associations.tsv",
                "gene-result-audit.tsv","gene-mask-ledger.tsv","gene-member-ledger.tsv","gene-variant-ledger.tsv","genotype-sample-ledger.tsv"))
            report.put(file+"_sha256",FollowupSupport.hash(work.resolve(file)));
        return report;
    }

    static Population population(SaigeGeneInputs.Prepared inputs,Path work) throws Exception {
        var data=inputs.structural();var spec=inputs.spec();var masks=new LinkedHashMap<Key,SaigeGeneMasks.Mask>();
        var expected=new LinkedHashSet<Key>();var cauchy=new LinkedHashSet<String>();long unmatched=0,members=0;
        Set<String> requested=new HashSet<>();for(String label:spec.masks().annotations())requested.addAll(Arrays.asList(label.split(";",-1)));
        try(var bed=data.open();var memberLedger=Files.newBufferedWriter(work.resolve("gene-member-ledger.tsv"),StandardCharsets.UTF_8);
            var maskLedger=Files.newBufferedWriter(work.resolve("gene-mask-ledger.tsv"),StandardCharsets.UTF_8)) {
            var variants=new HashMap<String,PlinkBedDataset.Variant>();for(var variant:bed.selectedVariants())variants.put(variant.id(),variant);
            memberLedger.write("group_ordinal\tRegion\toriginal_member_ordinal\tMarkerID\tannotation\toriginal_weight\tstatus\n");
            maskLedger.write("group_ordinal\tRegion\tGroup\tmax_MAF\tstatus\tMAC\tMAC_case\tMAC_control\tNumber_rare\tNumber_ultra_rare\tburden_selection_MAC\tRare_Variants\tUltra_Rare_Variants\n");
            for(var group:inputs.groups().groups()) {
                var selected=new ArrayList<Integer>();var positions=new HashSet<Long>();
                for(int i=0;i<group.variants().size();i++) {
                    String id=group.variants().get(i);var variant=variants.get(id);String status;
                    if(id.indexOf(',')>=0)throw new IOException("Comma-containing member ID is ambiguous in the original marker-list format; no ID rewritten");
                    if(variant==null) {unmatched++;status="absent-original-BIM-ID";if(!spec.allowUnmatched())throw new IOException("Original gene member is absent from literal BIM IDs: "+id);}
                    else if(!variant.chromosome().equals(spec.structural().chromosome()))
                        throw new IOException("Matched group member is on another chromosome; this explicit chromosome/model profile does not infer a cross-chromosome LOCO model: "+id);
                    else if(!requested.contains(group.annotations().get(i)))status="unrequested-annotation";
                    else {status="matched-requested-annotation";members++;selected.add(i);
                        if(!positions.add(variant.position()))throw new IOException("Tied source positions require separate original ordering qualification; no member reordered by an invented tie rule");}
                    memberLedger.write(group.ordinal()+"\t"+group.name()+"\t"+(i+1)+"\t"+id+"\t"+group.annotations().get(i)+"\t"
                            +(group.weightTokens()==null?"":group.weightTokens().get(i))+"\t"+status+"\n");
                }
                selected.sort(Comparator.comparingLong(i->variants.get(group.variants().get(i)).position()));
                var calls=new ArrayList<SaigeGeneMasks.Member>();int[] cohort=data.cohort();
                for(int i:selected) {
                    String id=group.variants().get(i);double[] raw=bed.readAllele1Dosages(variants.get(id)),sampled=new double[cohort.length];
                    for(int j=0;j<sampled.length;j++)sampled[j]=raw[cohort[j]];
                    var calculated=SaigeGenotypes.calculatePlink(sampled,data.binary(),spec.structural().alleleOrder(),spec.structural().imputation(),spec.masks().zeroCutoff(),spec.masks().zeroMac());
                    calls.add(new SaigeGeneMasks.Member(id,group.annotations().get(i),group.weightTokens()==null?null:group.weightTokens().get(i),calculated));
                }
                int regionRows=0;
                for(var mask:SaigeGeneMasks.calculate(calls,spec.masks(),cohort.length,data.binary())) {
                    Key key=new Key(group.name(),mask.annotation(),mask.maximumMaf());masks.put(key,mask);
                    String status=mask.omission();
                    if(status.isEmpty()&&spec.burden()&&mask.burdenSelectionMac()<spec.masks().minimumBurdenMac())status="below-original-minimum-burden-MAC";
                    if(status.isEmpty()){expected.add(key);regionRows++;status="expected-original-result";}
                    maskLedger.write(group.ordinal()+"\t"+group.name()+"\t"+mask.annotation()+"\t"+mask.maximumMaf()+"\t"+status+"\t"
                            +mask.minorCount()+"\t"+(data.binary()==null?"NA":mask.caseMinorCount())+"\t"+(data.binary()==null?"NA":mask.controlMinorCount())+"\t"
                            +mask.rare().size()+"\t"+mask.ultraRare().size()+"\t"+mask.burdenSelectionMac()+"\t"+String.join(",",mask.rare())+"\t"+String.join(",",mask.ultraRare())+"\n");
                }
                long presentAnnotations=spec.masks().annotations().stream().filter(a->calls.stream().anyMatch(m->Arrays.asList(a.split(";",-1)).contains(m.annotation()))).count();
                if(regionRows>0&&(presentAnnotations>1||spec.masks().maximumMafs().size()>1))cauchy.add(group.name());
            }
        }
        return new Population(masks,expected,cauchy,unmatched,members);
    }

    private static void verifyMarkerList(Population population,Path file,long maxBytes) throws Exception {
        bounded(file,maxBytes);var seen=new HashSet<Key>();var expected=new HashSet<Key>();
        population.masks().forEach((k,v)->{if(!v.rare().isEmpty()||!v.ultraRare().isEmpty())expected.add(k);});
        try(var reader=Files.newBufferedReader(file,StandardCharsets.UTF_8)) {
            if(!"Region\tGroup\tmax_MAF\tRare_Variants\tUltra_Rare_Variants".equals(SaigeGrmInputs.line(reader,1048576)))
                throw new IOException("Original gene marker-list schema changed");
            for(String line;(line=SaigeGrmInputs.line(reader,16*1048576))!=null;) {
                String[] fields=line.split("\t",-1);if(fields.length!=5)throw new IOException("Original marker-list row width changed");
                Key key=new Key(fields[0],fields[1],maf(fields[2]));var mask=population.masks().get(key);
                if(mask==null||!expected.contains(key)||!seen.add(key)||!fields[3].equals(String.join(",",mask.rare()))||!fields[4].equals(String.join(",",mask.ultraRare())))
                    throw new IOException("Original gene rare/ultra-rare marker identities or order differ from native source membership: "+key);
            }
        }
        if(!seen.equals(expected))throw new IOException("Original gene marker-list population is incomplete");
    }
    private static double maf(String text) throws IOException {
        try{double value=Double.parseDouble(text);if(!Double.isFinite(value)||value<=0||value>.5)throw new NumberFormatException();return value;}
        catch(NumberFormatException failure){throw new IOException("Invalid original gene MAF label",failure);}
    }
    private static void exact(String text,long expected,String name) throws IOException {
        try{if(new BigDecimal(text).compareTo(BigDecimal.valueOf(expected))!=0)throw new IOException("Original gene count differs: "+name);}
        catch(NumberFormatException failure){throw new IOException("Missing/invalid original gene count: "+name,failure);}
    }
    private static double numeric(String text){try{return Double.parseDouble(text);}catch(NumberFormatException failure){return Double.NaN;}}
    private static String append(String old,String reason){return old.isEmpty()?reason:old+";"+reason;}
    private static void bounded(Path file,long bytes) throws IOException {
        if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS)||Files.size(file)>bytes)
            throw new IOException("Original gene artifact missing,linked or beyond max_result_bytes: "+file.getFileName());
    }
}

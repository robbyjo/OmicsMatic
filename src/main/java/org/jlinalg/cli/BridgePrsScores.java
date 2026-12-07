/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.jlinalg.genetics.PlinkBedDataset;

/** Apply the deposited four-column BridgePRS weights using the study's autosomal PLINK 2 scoring rules. */
final class BridgePrsScores {
    private BridgePrsScores() {}
    record Model(String name,Path weights) {}
    record Weight(int model,String effect,String other,double beta) {}
    private static final class Counts {
        int total, absent, duplicateIds, alleleMismatch, otherMismatch, used, noFounderCalls;
    }
    private record Scores(double[] sum,int[] observed,int[] named) {
        Scores(int n) {this(new double[n],new int[n],new int[n]);}
    }

    private static List<Model> models(Map<String,String> opts,Map<String,String> hashes) throws IOException {
        if (opts.containsKey("models")==opts.containsKey("weights"))
            throw new IOException("Supply exactly one of --weights and --models");
        if(opts.containsKey("weights")) return List.of(new Model("score",Path.of(opts.get("weights"))));
        Path list=BridgePrsLocusData.file(Path.of(opts.get("models")).toAbsolutePath().normalize());
        hashes.put(list.toString(),FollowupSupport.hash(list));
        var models=new ArrayList<Model>();var names=new HashSet<String>();
        try(var reader=Files.newBufferedReader(list)) {
            if(!"model\tfile".equals(reader.readLine())) throw new IOException("The model manifest header must be model and file (tab-separated)");
            for(String line;(line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length!=2 || f[0].isBlank() || f[1].isBlank() || !names.add(f[0]))
                    throw new IOException("Missing or duplicate model in "+line);
                models.add(new Model(f[0],list.getParent().resolve(f[1]).normalize()));
            }
        }
        if(models.isEmpty())throw new IOException("No models in "+list);
        return models;
    }

    private static void readWeights(Model model,int index,Counts counts,Map<String,List<Weight>> weights,
            java.util.Set<String> typed, java.util.Set<String> repeated, boolean ignoreDuplicates) throws IOException {
        var seen=new HashSet<String>();
        try(var reader=FollowupSupport.textReader(BridgePrsLocusData.file(model.weights()))) {
            String first=reader.readLine();
            if(first==null || !List.of(BridgePrsLocusData.fields(first)).equals(List.of("snp","effect.allele","ref.allele","effect")))
                throw new IOException("Expected the deposited header snp effect.allele ref.allele effect in "+model.weights());
            for(String line;(line=reader.readLine())!=null;) {
                String[] f=BridgePrsLocusData.fields(line);
                if(f.length!=4)throw new IOException("Invalid weight row in "+model.name()+": "+line);
                counts.total++;
                if(!typed.contains(f[0])){counts.absent++;continue;}
                if(repeated.contains(f[0])) {
                    if(!ignoreDuplicates) throw new IOException("Genotype ID occurs multiple times: "+f[0]+". Resolve the BIM ID or request --ignore-dup-ids true.");
                    counts.duplicateIds++;continue;
                }
                if(!seen.add(f[0]))throw new IOException("Duplicate matched weight for "+f[0]+" in "+model.name());
                weights.computeIfAbsent(f[0],id->new ArrayList<>())
                        .add(new Weight(index,f[1],f[2],BridgePrsLocusData.numeric(f[3])));
            }
        }
    }

    static Map<String,Object> run(Map<String,String> opts,Path stage,List<String> warnings) throws IOException {
        var hashes=new LinkedHashMap<String,String>();
        var models=models(opts,hashes);
        boolean ignoreDuplicates=FollowupSupport.bool(opts,"ignore-dup-ids",false);
        Path bed=Path.of(FollowupSupport.required(opts,"bfile"));
        for(String ext:List.of(".bed",".bim",".fam")) {
            Path p=BridgePrsLocusData.file(Path.of(bed+ext));hashes.put(p.toString(),FollowupSupport.hash(p));
        }
        var typed=new HashSet<String>();var repeated=new HashSet<String>();
        try(var reader=Files.newBufferedReader(Path.of(bed+".bim"))) {
            for(String line;(line=reader.readLine())!=null;) {
                String[] f=BridgePrsLocusData.fields(line);
                if(f.length!=6)throw new IOException("Invalid BIM row");
                if(!typed.add(f[1]))repeated.add(f[1]);
            }
        }
        var counts=new ArrayList<Counts>();
        Map<String,List<Weight>> weights=new HashMap<>();
        for(int i=0;i<models.size();i++) {
            Model model=models.get(i);Counts c=new Counts();counts.add(c);
            readWeights(model,i,c,weights,typed,repeated,ignoreDuplicates);
            hashes.put(model.weights().toString(),FollowupSupport.hash(model.weights()));
        }
        if(weights.isEmpty())throw new IOException("No model SNPs overlap the genotype variant IDs");
        // Only matched variants are decoded; a many-model manifest shares the same BED pass.
        try(var data=PlinkBedDataset.open(bed,weights.keySet(),PlinkBedDataset.Limits.defaults(),PlinkBedDataset.AllelePolicy.QC_ALLOW_MISSING)) {
            List<PlinkBedDataset.Sample> samples=data.samples();
            List<Scores> scores=new ArrayList<>();
            for(Model ignored:models)scores.add(new Scores(samples.size()));
            for(var v:data.selectedVariants()) {
                if(!v.chromosome().matches("(?i)(?:chr)?(?:[1-9]|1[0-9]|2[0-2])"))
                    throw new IOException("Matched non-autosomal variant "+v.id()+"; select diploid autosomal genotypes for the P076 score");
                double[] dosage;
                if(v.resolvedAlleles()) {
                    dosage=data.readAllele1Dosages(v);
                } else {
                    // A monomorphic PLINK BIM may use 0 for its unobserved allele.
                    byte[] row=data.readPackedRow(v);dosage=new double[samples.size()];
                    for(int i=0;i<dosage.length;i++) {
                        int call=(row[i/4] >>> ((i%4)*2)) & 3;
                        dosage[i]=switch(call){case 0 -> 2;case 2 -> 1;case 3 -> 0;default -> Double.NaN;};
                    }
                }
                int founders=0;double total=0;
                for(int i=0;i<dosage.length;i++) if(samples.get(i).founder()&&Double.isFinite(dosage[i])) {
                    founders++;total+=dosage[i];
                }
                double mean=founders==0?1:total/founders;
                for(Weight w:weights.get(v.id())) {
                    Counts c=counts.get(w.model());
                    boolean forward=w.effect().equals(v.allele1()),reverse=w.effect().equals(v.allele2());
                    if(forward==reverse || w.effect().equals(".") || w.effect().equals("0")){c.alleleMismatch++;continue;}
                    if(!w.other().equals(forward?v.allele2():v.allele1()))c.otherMismatch++;
                    if(founders==0)c.noFounderCalls++;
                    c.used++;
                    Scores score=scores.get(w.model());
                    for(int i=0;i<dosage.length;i++) {
                        boolean called=Double.isFinite(dosage[i]);
                        double g=called?dosage[i]:mean;
                        if(reverse)g=2-g;
                        score.sum()[i]+=g*w.beta();
                        if(called){score.observed()[i]+=2;score.named()[i]+=(int)g;}
                    }
                }
            }
            try(var out=Files.newBufferedWriter(stage.resolve("scores.tsv"));
                var summary=Files.newBufferedWriter(stage.resolve("model-coverage.tsv"))) {
                out.write("model\tFID\tIID\tALLELE_CT\tDENOM\tNAMED_ALLELE_DOSAGE_SUM\tSCORE1_AVG\tSCORE1_SUM\tprofile_score\n");
                summary.write("model\tweights\tabsent_id\tduplicate_genotype_id\teffect_allele_mismatch\tother_allele_mismatch\tused\tno_founder_calls\n");
                boolean any=false;
                for(int m=0;m<models.size();m++) {
                    String name=models.get(m).name();
                    Counts c=counts.get(m);Scores s=scores.get(m);
                    summary.write(name+"\t"+c.total+"\t"+c.absent+"\t"+c.duplicateIds+"\t"+c.alleleMismatch+"\t"+c.otherMismatch+"\t"+c.used+"\t"+c.noFounderCalls+"\n");
                    if(c.used==0){warnings.add(name+" had no scoreable SNPs. Check allele labels and genome build.");continue;}
                    any=true;
                    if(c.absent+c.duplicateIds+c.alleleMismatch>0)
                        warnings.add(name+" used "+c.used+" of "+c.total+" weights. See model-coverage.tsv for unmatched IDs and alleles.");
                    if(c.otherMismatch>0)warnings.add(name+": "+c.otherMismatch+" other-allele labels differ. The published PLINK command matches the named effect allele only; verify harmonization.");
                    if(c.noFounderCalls>0)warnings.add(name+": "+c.noFounderCalls+" variants have no founder calls; the original missing-dosage fallback is one copy.");
                    for(int i=0;i<samples.size();i++) {
                        var sample=samples.get(i);double sum=s.sum()[i],avg=sum/(2.0*c.used);
                        if(!Double.isFinite(sum))throw new IOException("Nonfinite score for "+sample.individualId());
                        out.write(name+"\t"+sample.familyId()+"\t"+sample.individualId()+"\t"+s.observed()[i]+"\t"+(2L*c.used)
                                +"\t"+s.named()[i]+"\t"+avg+"\t"+sum+"\t"+(avg*s.observed()[i])+"\n");
                    }
                }
                if(!any)throw new IOException("No model has scoreable alleles; verify effect allele labels and genome build");
            }
            return Map.of("source_sha256",hashes,"models",models.size(),"samples",samples.size(),
                    "genotype_scope","biallelic diploid autosomal hard calls","missing_dosages","mean from called founders; one when no founder calls");
        }
    }
}

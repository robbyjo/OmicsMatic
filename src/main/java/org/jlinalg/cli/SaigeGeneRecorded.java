/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;

/** Native reconstruction inside a byte-verified original gene evidence bundle.
 * This never opens a live R runtime or admits an arbitrary external RDA.
 */
final class SaigeGeneRecorded {
    private SaigeGeneRecorded() { }
    static final List<String> MODEL=List.of("manifest.yaml","analysis-status.json","results.json","session.json",
            "native-audit.json","supplied-recipe.json","phenotype-admission.json","cohort-ledger.tsv",
            "original-model.json","null-model.rda","variance-ratios.tsv");

    static SaigeGeneInputs.Prepared prepare(Path saved,SaigeGeneInputs.Spec spec,Path work) throws Exception {
        var model=model(saved.resolve("model"),spec);
        Path prefix=saved.resolve("inputs/genotypes");var immutable=new LinkedHashMap<Path,String>();
        long bytes=0;for(String suffix:List.of(".bed",".bim",".fam")){
            Path file=Path.of(prefix+suffix);var pin=NextflowFiles.pin(file,spec.structural().maxBytes(),()->{});
            bytes=Math.addExact(bytes,pin.bytes());immutable.put(file,pin.sha256());
        }
        if(bytes>spec.structural().maxBytes())throw new IOException("Captured whole genotype exceeds original capacity");
        var allIds=new LinkedHashSet<String>();
        try(var reader=Files.newBufferedReader(Path.of(prefix+".bim"),StandardCharsets.UTF_8)) {
            for(String line;(line=SaigeGrmInputs.line(reader,16384))!=null;) {
                if(line.isBlank())continue;String[] f=line.strip().split("[ \\t]+");
                if(f.length!=6||allIds.size()>=spec.structural().maxVariants()||!allIds.add(f[1]))
                    throw new IOException("Captured original BIM population differs");
                if(!java.util.stream.IntStream.rangeClosed(1,22).mapToObj(String::valueOf).toList().contains(f[0]))
                    throw new IOException("Captured declared diploid-autosomal chromosome differs");
            }
        }
        int[] y=null;if(model.trait().equals("binary")){double[] outcomes=model.y();y=new int[outcomes.length];for(int i=0;i<y.length;i++)y[i]=(int)outcomes[i];}
        int[] cohort;int sourceSamples;var decisions=new ArrayList<SaigeSingleInputs.Decision>();
        try(var bed=PlinkBedDataset.open(prefix,allIds,new PlinkBedDataset.Limits(spec.structural().maxSamples(),
                spec.structural().maxVariants(),spec.structural().maxVariants(),spec.structural().maxBytes(),1073741824L,16384),PlinkBedDataset.AllelePolicy.QC_ALLOW_MISSING)) {
            sourceSamples=bed.samples().size();cohort=SaigeGenotypes.cohortIndices(bed.samples(),model.ids());
            if(!spec.structural().allowExtras()&&sourceSamples!=cohort.length
                    ||Math.multiplyExact((long)sourceSamples,allIds.size())>spec.structural().maxCells())
                throw new IOException("Captured cohort/extras/whole genotype work differs from original request");
            var positions=new HashMap<String,Integer>();for(int i=0;i<model.ids().size();i++)positions.put(model.ids().get(i),i);
            try(var writer=Files.newBufferedWriter(work.resolve("genotype-sample-ledger.tsv"),StandardCharsets.UTF_8)) {
                writer.write("IID\tgenotype_index\tmodel_index\tstatus\n");
                for(int i=0;i<bed.samples().size();i++){String id=bed.samples().get(i).individualId();Integer position=positions.get(id);
                    writer.write(id+"\t"+i+"\t"+(position==null?"":position)+"\t"+(position==null?"extra-not-analyzed":"model-participant")+"\n");}
            }
            for(var variant:bed.selectedVariants()) {
                if(!variant.chromosome().equals(spec.structural().chromosome())) {
                    decisions.add(new SaigeSingleInputs.Decision(variant.id(),variant.chromosome(),variant.position(),variant.allele1(),variant.allele2(),"excluded-other-chromosome",null));continue;
                }
                if(!variant.resolvedAlleles())throw new IOException("Unresolved original captured allele");
                double[] source=bed.readAllele1Dosages(variant),sampled=new double[cohort.length];for(int i=0;i<cohort.length;i++)sampled[i]=source[cohort[i]];
                var calls=SaigeGenotypes.calculatePlink(sampled,y,spec.structural().alleleOrder(),spec.structural().imputation(),spec.masks().zeroCutoff(),spec.masks().zeroMac());
                decisions.add(new SaigeSingleInputs.Decision(variant.id(),variant.chromosome(),variant.position(),variant.allele1(),variant.allele2(),"eligible",calls.summary()));
            }
        }
        var structural=new SaigeSingleInputs.Prepared(spec.structural(),model,prefix,allIds,decisions,sourceSamples,cohort,y,immutable);
        SaigeGeneInputs.writeVariantLedger(spec,structural,work);
        Path groupFile=saved.resolve("inputs/original.groups");String groupHash=FollowupSupport.hash(groupFile);
        var groups=SaigeGeneGroups.read(groupFile,new SaigeGeneGroups.Limits(spec.structural().maxBytes(),spec.structural().maxBytes(),16*1048576,spec.maxGroups(),spec.maxOccurrences()),()->{});
        if(groups.groups().isEmpty())throw new IOException("Captured original gene population is empty");
        var names=new HashSet<String>();for(var group:groups.groups())
            if(!names.add(group.name())||new HashSet<>(group.variants()).size()!=group.variants().size()
                    ||Math.multiplyExact((long)cohort.length,group.variants().size())>spec.maxGroupCells())
                throw new IOException("Captured original gene identity/capacity differs");
        NextflowFiles.writeJson(work.resolve("original-group-format.json"),groups.report());
        var inputs=new SaigeGeneInputs.Prepared(spec,structural,groupFile,groups,Map.of(groupFile,groupHash));inputs.verify();return inputs;
    }

    private static SaigeModelBundle.Model model(Path root,SaigeGeneInputs.Spec spec) throws Exception {
        var immutable=new LinkedHashMap<Path,String>();for(String name:MODEL)immutable.put(root.resolve(name),NextflowFiles.pin(root.resolve(name),spec.structural().maxBytes(),()->{}).sha256());
        var options=new org.yaml.snakeyaml.LoaderOptions();options.setMaxAliasesForCollections(0);options.setNestingDepthLimit(64);options.setCodePointLimit(16*1048576);
        var manifest=SaigeGrmInputs.map(new org.yaml.snakeyaml.Yaml(new org.yaml.snakeyaml.constructor.SafeConstructor(options)).load(NextflowFiles.utf8(NextflowFiles.bytes(root.resolve("manifest.yaml"),16*1048576))));
        if(!"original-saige-typed-audited-operation".equals(manifest.get("operation"))||!"completed-with-review-warnings".equals(manifest.get("analysis_status")))
            throw new IOException("Captured model lacks original completed typed-fit provenance");
        var pins=SaigeGrmInputs.map(manifest.get("output_sha256"));for(String name:MODEL)
            if(!name.equals("manifest.yaml")&&!immutable.get(root.resolve(name)).equals(pins.get(name)))throw new IOException("Captured typed-model manifest differs: "+name);
        var results=SaigeNullInputs.json(root.resolve("results.json"),1048576);var recipe=SaigeNullInputs.json(root.resolve("supplied-recipe.json"),2*1048576);
        var status=SaigeNullInputs.json(root.resolve("analysis-status.json"),1048576);var session=SaigeNullInputs.json(root.resolve("session.json"),32*1048576);
        var admission=SaigeNullInputs.json(root.resolve("phenotype-admission.json"),2*1048576);var audit=SaigeNullInputs.json(root.resolve("native-audit.json"),8*1048576);
        SaigeGeneBundle.runtimeFamily(session);
        if(!"completed-with-review-warnings".equals(status.get("status"))||!status.get("status").equals(results.get("status"))
                ||!"fit-null".equals(results.get("operation"))||!"fit-null".equals(recipe.get("operation"))||!"fit-null".equals(audit.get("operation"))
                ||!spec.structural().assembly().equals(results.get("assembly_declaration"))||!spec.structural().assembly().equals(recipe.get("assembly")))
            throw new IOException("Captured typed-model operation/assembly/admission differs");
        for(String[] pair:List.of(new String[]{"native_audit_sha256","native-audit.json"},new String[]{"recipe_sha256","supplied-recipe.json"},
                new String[]{"null_model_sha256","null-model.rda"},new String[]{"variance_ratios_sha256","variance-ratios.tsv"},
                new String[]{"original_model_export_sha256","original-model.json"},new String[]{"cohort_ledger_sha256","cohort-ledger.tsv"},new String[]{"phenotype_admission_sha256","phenotype-admission.json"}))
            if(!immutable.get(root.resolve(pair[1])).equals(results.get(pair[0])))throw new IOException("Captured original model result identity differs: "+pair[1]);
        for(String key:List.of("null_model_sha256","variance_ratios_sha256","original_model_export_sha256"))
            if(!Objects.equals(results.get(key),audit.get(key)))throw new IOException("Captured original null audit/result differ");
        var exported=SaigeNullInputs.json(root.resolve("original-model.json"),512*1048576);
        SaigeGrmInputs.whole(admission,"model_export_cells_bound",1,spec.structural().maxModelCells());
        var fit=SaigeNullInputs.read(root.resolve("supplied-recipe.json"));
        String trait=SaigeGrmInputs.text(results,"trait_type");boolean loco=SaigeModelBundle.booleanField(results,"loco"),sparse=SaigeModelBundle.booleanField(results,"sparse_variance_ratio");
        if(!Set.of("binary","quantitative").contains(trait)||!trait.equals(fit.trait())||!trait.equals(exported.get("trait_type"))
                ||fit.loco()!=loco||fit.sparseRatio()!=sparse||!Boolean.valueOf(fit.sparse()).equals(results.get("sparse_fit"))
                ||!Boolean.valueOf(fit.covariateOffset()).equals(exported.get("covariate_offset"))||!Boolean.TRUE.equals(exported.get("converged"))||!Boolean.valueOf(loco).equals(exported.get("loco")))
            throw new IOException("Captured original fitted trait/LOCO/variance-ratio provenance differs");
        var ids=new ArrayList<String>();for(Object value:NextflowFiles.list(exported.get("sample_ids")))ids.add(NextflowFiles.text(value));
        if(ids.isEmpty()||ids.size()>spec.structural().maxSamples()||new HashSet<>(ids).size()!=ids.size())throw new IOException("Captured original model IIDs differ");
        int n=ids.size(),p=(int)SaigeGrmInputs.whole(admission,"design_columns",1,128);double[] x=new double[Math.multiplyExact(n,p)];
        var design=NextflowFiles.list(exported.get("design"));if(design.size()!=n)throw new IOException("Captured original design dimensions differ");
        for(int i=0;i<n;i++)System.arraycopy(SaigeNullAudit.vector(design.get(i),p),0,x,i*p,p);
        double[] y=SaigeNullAudit.vector(exported.get("outcomes"),n),theta=SaigeNullAudit.vector(exported.get("theta"),2);
        if(theta[0]<=0||theta[1]<0)throw new IOException("Captured original variance components invalid");
        var selected=SaigeGrmInputs.map(exported.get("base"));
        if(loco){var models=NextflowFiles.list(exported.get("loco_models"));if(models.size()!=22)throw new IOException("Whole original22-LOCO export missing");selected=SaigeGrmInputs.map(models.get(Integer.parseInt(spec.structural().chromosome())-1));}
        double[] mu=SaigeNullAudit.vector(selected.get("fitted"),n),res=SaigeNullAudit.vector(selected.get("residuals"),n);
        for(int i=0;i<n;i++)if(trait.equals("binary")&&(y[i]!=0&&y[i]!=1||mu[i]<=0||mu[i]>=1)
                ||Math.abs(y[i]-mu[i]-res[i])>1e-10*(1+Math.abs(y[i])+Math.abs(mu[i])))throw new IOException("Captured original cohort/outcome/residual identity differs");
        if(sparse)for(String name:List.of("grm.mtx","sample-ids.txt")) {
            Path file=root.resolve(name);String hash=NextflowFiles.pin(file,spec.structural().maxBytes(),()->{}).sha256();
            if(!hash.equals(pins.get("inputs/"+name)))throw new IOException("Captured original stored sparse matrix/sample identity differs");immutable.put(file,hash);
        }
        return new SaigeModelBundle.Model(root,results,recipe,exported,ids,trait,loco,sparse,y,mu,res,x,p,theta[0],immutable);
    }
}

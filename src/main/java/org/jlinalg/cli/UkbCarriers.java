/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R047 qualifying-variant carriers and ancestry-specific contrasts. One sorted gene at a time. */
final class UkbCarriers {
    private static final Set<String> GROUPS=Set.of("NFE","ASJ","AFR","EAS","SAS");
    private static final String[] VARIANTS=("gene variant chrom consequence kind gnomad_global gnomad_popmax "
            +"gnomad_hom ukb_maf qc_fail revel mtr_percentile gene_mtr_percentile cadd cds_overlap").split(" ");
    private static final String[] SAMPLES="sample ancestry wes wgs freemix ccds10 sex_match phenotype".split(" ");
    private static final String[] ADJUST="age sex pc1 pc2 pc3 pc4 batch".split(" ");
    private static final String[] KEYS="gene variant sample genotype".split(" ");
    private final Map<String,String> opts;
    private final Map<String,Integer> index=new HashMap<>();
    private final List<Person> people=new ArrayList<>();
    private final Map<String,BitSet> strata=new TreeMap<>();
    private final Set<String> caution=new HashSet<>();
    private final BitSet cases=new BitSet();
    private final Map<String,Long> exclusions=new TreeMap<>();
    private final Map<String,Burden> models=new TreeMap<>();
    private final String panel,trait,unlisted;
    private final boolean binary,excludeSingle,exempt,transform,individuals;
    private boolean enoughValues;
    private long annotations,missingMeasurements,omitted,genotypes,contrasts,removed,invalidFits,redundant;
    private int genes;

    static int run(String[] args, PrintStream out, PrintStream err) {
        var m=options(Arrays.copyOfRange(args,1,args.length),Set.of("out","samples","variants","genotypes","cautions",
                "trait","panel","type","ptv-revel","rec-single","unlisted","transform","individuals"));
        return VariantScoreAnalysis.execute("ukb-collapse-meta","carriers",Map.of("out",required(m,"out")),out,err,
                (dir,meta,warnings)->new UkbCarriers(m).analyze(dir,meta,warnings));
    }

    private static String choice(Map<String,String> m,String key,String... allowed) throws IOException {
        String value=required(m,key);
        if (!Arrays.asList(allowed).contains(value))
            throw new IOException("Choose --"+key+" "+String.join("|",allowed));
        return value;
    }

    private UkbCarriers(Map<String,String> m) throws IOException {
        opts=m;
        trait=id(required(m,"trait"),"trait");
        panel=choice(m,"panel","WES","WGS");
        binary=choice(m,"type","binary","quantitative").equals("binary");
        unlisted=choice(m,"unlisted","reference","missing","error");
        exempt=choice(m,"ptv-revel","exempt","require").equals("exempt");
        excludeSingle=choice(m,"rec-single","exclude","noncarrier").equals("exclude");
        individuals=m.containsKey("individuals") && choice(m,"individuals","yes","no").equals("yes");
        if (binary && m.containsKey("transform")) throw new IOException("Remove --transform for binary traits");
        transform=!binary && choice(m,"transform","within","supplied").equals("within");
    }

    private static String id(String s,String name) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.equals("NA") || s.contains("\"") || s.contains("\uFFFD")
                || s.chars().anyMatch(Character::isISOControl)) throw new IOException("Invalid "+name+" identifier");
        return s;
    }
    private static int flag(CSVRecord r,String name) throws IOException {
        return switch(field(r,name)) {
            case "0" -> 0;
            case "1" -> 1;
            default -> throw new IOException("Expected 0 or 1 for "+name+" at row "+r.getRecordNumber());
        };
    }
    private static double fraction(CSVRecord r,String name) throws IOException {
        double value=number(field(r,name),name);
        if (value<0 || value>1) throw new IOException("Expected a fraction in [0,1] for "+name);
        return value;
    }

    private record Person(String sample,UkbCarrierRegression.Sample covariates) {}
    private void samples(Pin file) throws IOException {
        Set<Double> values=new HashSet<>();
        try (var table=open(file.path(),SAMPLES)) {
            if (!binary && !table.getHeaderNames().containsAll(List.of(ADJUST)))
                throw new IOException("Supply quantitative columns "+String.join(", ",ADJUST));
            for (var r:table) {
                int i=people.size();
                String name=id(field(r,"sample"),"sample"),group=field(r,"ancestry");
                if (index.putIfAbsent(name,i)!=null) throw new IOException("Duplicate sample at row "+r.getRecordNumber());
                if (!GROUPS.contains(group)) throw new IOException("Use NFE, AFR, EAS, SAS or ASJ for ancestry");
                int wes=flag(r,"wes"),wgs=flag(r,"wgs"),match=flag(r,"sex_match");
                double contam=fraction(r,"freemix"),coverage=fraction(r,"ccds10");
                String reason=wes+wgs!=2 ? "UNPAIRED" : contam>0.04 ? "FREEMIX" :
                        coverage<0.945 ? "COVERAGE" : match==0 ? "SEX_MISMATCH" :
                        field(r,"phenotype").equals("NA") ? "NO_TRAIT" : null;
                UkbCarrierRegression.Sample data=null;
                if (reason==null && !binary) {
                    for (String k:ADJUST) if (field(r,k).equals("NA")) reason="NO_COVARIATE";
                    if (reason==null) {
                        double value=number(field(r,"phenotype"),"phenotype");
                        if (values.size()<20) values.add(value==0 ? 0.0 : value);
                        data=new UkbCarrierRegression.Sample(value,number(field(r,"age"),"age"),flag(r,"sex"),
                                number(field(r,"pc1"),"pc1"),number(field(r,"pc2"),"pc2"),
                                number(field(r,"pc3"),"pc3"),number(field(r,"pc4"),"pc4"),id(field(r,"batch"),"batch"));
                    }
                }
                people.add(new Person(name,data));
                if (reason!=null) exclusions.merge(reason,1L,Long::sum);
                else {
                    strata.computeIfAbsent(group,k->new BitSet()).set(i);
                    if (binary && flag(r,"phenotype")==1) cases.set(i);
                }
            }
        }
        if (people.isEmpty()) throw new IOException("Empty sample table");
        enoughValues=binary || values.size()>=20;
    }

    private static BitSet intersect(BitSet a,BitSet b) {
        var result=(BitSet)a.clone();
        result.and(b);
        return result;
    }

    private static final class Burden {
        final BitSet any=new BitSet(),two=new BitSet(),missing=new BitSet();
        int variants;
        void add(BitSet one,BitSet biallelic,BitSet unknown) {
            variants++;
            two.or(intersect(one,any));
            two.or(biallelic);
            any.or(one);
            any.or(biallelic);
            missing.or(unknown);
        }
    }

    private record Tables(TableWriter strata,TableWriter audit,TableWriter assignments) {}

    private record Cached(BitSet samples,int[] positions,UkbCarrierRegression.Design design) {}
    private final Map<String,Cached> complete=new HashMap<>();

    private UkbCarrierRegression.Fit regression(String ancestry,BitSet usable,BitSet carriers) throws IOException {
        Cached cached=complete.get(ancestry);
        if (cached==null || !cached.samples.equals(usable)) {
            var rows=new ArrayList<UkbCarrierRegression.Sample>(usable.cardinality());
            int[] positions=new int[people.size()];
            for (int i=usable.nextSetBit(0);i>=0;i=usable.nextSetBit(i+1)) {
                positions[i]=rows.size();
                rows.add(people.get(i).covariates);
            }
            cached=new Cached(usable,positions,UkbCarrierRegression.prepare(rows,transform));
            if (usable.equals(strata.get(ancestry))) complete.put(ancestry,cached);
        }
        var local=new BitSet();
        for (int i=carriers.nextSetBit(0);i>=0;i=carriers.nextSetBit(i+1)) local.set(cached.positions[i]);
        return cached.design.fit(local);
    }

    private void finish(String gene,Tables output) throws IOException {
        genes++;
        boolean filtered=caution.contains(gene);
        if (filtered) removed++;
        for (var entry:models.entrySet()) {
            String model=entry.getKey(),mask=panel+"."+model;
            Burden b=entry.getValue();
            boolean rec=model.equals("CDS.rec");
            BitSet positive=rec ? b.two : b.any;
            for (var group:strata.entrySet()) {
                BitSet eligible=group.getValue();
                String ancestry=group.getKey();
                BitSet carriers=intersect(positive,eligible);
                BitSet missing=intersect(b.missing,eligible);
                missing.andNot(positive);
                BitSet excluded=new BitSet();
                if (rec && excludeSingle) {
                    excluded=intersect(b.any,eligible);
                    excluded.andNot(positive);
                    excluded.andNot(missing);
                }
                BitSet usable=(BitSet)eligible.clone();
                usable.andNot(missing);
                usable.andNot(excluded);
                int n=usable.cardinality(),k=carriers.cardinality();
                String status=filtered ? "CAUTION" : !enoughValues ? "TOO_FEW_VALUES" :
                        n==0 ? "NO_OBSERVATIONS" : "OK";
                int rank=0;
                if (status.equals("OK")) {
                    if (output.assignments!=null) {
                        for (int i=eligible.nextSetBit(0);i>=0;i=eligible.nextSetBit(i+1)) {
                            String call=carriers.get(i) ? "CARRIER" : missing.get(i) ? "UNKNOWN" :
                                    excluded.get(i) ? "SINGLE_EXCLUDED" : "NONCARRIER";
                            output.assignments.printRecord(gene,mask,ancestry,people.get(i).sample,call);
                        }
                    }
                    if (binary) {
                        int a=intersect(cases,carriers).cardinality(),nc=intersect(cases,usable).cardinality();
                        output.strata.printRecord(trait,gene,mask,ancestry,a,nc-a,k-a,n-nc-k+a);
                        status=nc<5 || nc==n ? "LOW_MARGIN" : k==0 || k==n ? "CONSTANT" : "OK";
                        contrasts++;
                    } else {
                        var fit=regression(ancestry,usable,carriers);
                        rank=fit.rank();
                        status=fit.status();
                        if (status.equals("OK") || status.equals("OK_REDUNDANT")) {
                            if (!status.equals("OK")) redundant++;
                            output.strata.printRecord(trait,gene,mask,ancestry,fit.beta(),fit.se());
                            contrasts++;
                        } else invalidFits++;
                    }
                }
                output.audit.printRecord(gene,mask,ancestry,b.variants,k,n-k,missing.cardinality(),excluded.cardinality(),
                        binary ? "NA" : rank,status);
            }
        }
        models.clear();
    }

    private static String key(CSVRecord r) throws IOException {
        return id(field(r,"gene"),"gene")+"\t"+id(field(r,"variant"),"variant");
    }

    private void scan(Pin variants,Pin calls,Path dir) throws IOException {
        String header="trait gene mask ancestry "+(binary ?
                "case_carriers case_noncarriers control_carriers control_noncarriers" : "beta se");
        try (var sites=open(variants.path(),VARIANTS);
             var matrix=open(calls.path(),KEYS);
             var audit=output(dir,"models.tsv","gene","variant","model","status");
             var summary=output(dir,"counts.tsv","gene","mask","ancestry","variants","carriers","noncarriers",
                     "unknown","single_excluded","rank","status");
             var data=output(dir,binary ? "binary.tsv" : "quantitative.tsv",header.split(" "));
             var assignments=individuals ? output(dir,"assignments.tsv","gene","mask","ancestry","sample","status") : null) {
            var tables=new Tables(data,summary,assignments);
            var it=matrix.iterator();
            CSVRecord call=it.hasNext() ? it.next() : null;
            String last=null,previous=null,chrom=null;
            var seen=new BitSet();
            var one=new BitSet();
            var two=new BitSet();
            var missing=new BitSet();
            for (var r:sites) {
                String current=key(r),gene=r.get("gene"),variant=r.get("variant");
                if (last!=null && last.compareTo(current)>=0)
                    throw new IOException("Supply unique annotations sorted as text by gene and variant");
                if (!gene.equals(previous)) {
                    if (previous!=null) finish(previous,tables);
                    chrom=field(r,"chrom");
                }
                if (!field(r,"chrom").equals(chrom)) throw new IOException("One chromosome required per gene");
                annotations++;
                last=current;
                previous=gene;
                seen.clear();
                one.clear();
                two.clear();
                missing.clear();
                while (call!=null && current.equals(key(call))) {
                    genotypes++;
                    Integer i=index.get(field(call,"sample"));
                    if (i==null || seen.get(i)) throw new IOException("Unknown or repeated genotype sample at row "+call.getRecordNumber());
                    seen.set(i);
                    switch (field(call,"genotype")) {
                        case "0" -> { }
                        case "1" -> one.set(i);
                        case "2" -> two.set(i);
                        case "HEMI" -> {
                            if (!chrom.equals("X")) throw new IOException("HEMI is restricted to chromosome X");
                            two.set(i);
                        }
                        case "NA" -> missing.set(i);
                        default -> throw new IOException("Genotype must be 0, 1, 2, HEMI or NA");
                    }
                    call=it.hasNext() ? it.next() : null;
                }
                if (call!=null && current.compareTo(key(call))>0)
                    throw new IOException("Sort genotype rows by gene and variant and check annotation keys");
                int absent=people.size()-seen.cardinality();
                if (absent>0) {
                    omitted+=absent;
                    if (unlisted.equals("error")) throw new IOException("Genotypes are incomplete under --unlisted error");
                    if (unlisted.equals("missing")) {
                        seen.flip(0,people.size());
                        missing.or(seen);
                    }
                }
                var decisions=UkbQualifyingModels.evaluate(r,exempt);
                for (var e:decisions.entrySet()) {
                    String model=e.getKey(),status=e.getValue();
                    audit.printRecord(gene,variant,model,status);
                    if (status.startsWith("MISSING_")) missingMeasurements++;
                    if (status.equals("PASS"))
                        models.computeIfAbsent(model,k->new Burden()).add(one,two,missing);
                }
            }
            if (call!=null) throw new IOException("Trailing genotype rows without matching annotation. Check sorting");
            if (last==null || genotypes==0) throw new IOException("Supply annotation and genotype rows");
            finish(previous,tables);
        }
    }

    private void analyze(Path dir,Map<String,Object> meta,List<String> warnings) throws Exception {
        meta.put("study","R047");
        meta.put("options",opts);
        var inputs=new LinkedHashMap<String,Pin>();
        for (String name:List.of("samples","variants","genotypes","cautions")) {
            if (name.equals("cautions") && !opts.containsKey(name)) continue;
            Pin p=input(opts,name);
            inputs.put(name,p);
            meta.put(name+"_sha256",p.sha256());
        }
        if (inputs.containsKey("cautions")) {
            try (var genes=open(inputs.get("cautions").path(),"gene")) {
                for (var row:genes)
                    if (!caution.add(id(field(row,"gene"),"gene"))) throw new IOException("Duplicate caution gene");
            }
            if (caution.isEmpty()) throw new IOException("No genes supplied in --cautions");
            warnings.add("Verify the supplied caution list against Table S22. Received "+caution.size()+" distinct genes.");
        } else warnings.add("CAUTION FILTER SKIPPED. Supply --cautions with the study's 61 genes to exclude batch/site effects.");
        samples(inputs.get("samples"));
        scan(inputs.get("variants"),inputs.get("genotypes"),dir);
        for (Pin file:inputs.values()) file.check();
        meta.put("sample_rows",people.size());
        meta.put("sample_exclusions",exclusions);
        meta.put("genes",genes);
        meta.put("filtered_genes",removed);
        meta.put("annotation_rows",annotations);
        meta.put("genotype_rows",genotypes);
        meta.put("unlisted_genotypes",omitted);
        meta.put("missing_model_measurements",missingMeasurements);
        meta.put("exported_strata",contrasts);
        warnings.add("Keep all inputs and results private. Confirm paired sample QC, panel and ancestry, annotation releases, "
                +"allele frequencies and the cohort failure fraction before pooling. Review models.tsv and counts.tsv.");
        warnings.add("Check your PTV REVEL policy and recessive single-copy decision. Two distinct heterozygous calls "
                +"are putative compound heterozygotes. Phase has not been established.");
        if (omitted>0) warnings.add(omitted+" unlisted sample/variant pairs treated as "+unlisted+
                ". Verify callability. Explicit NA is always unknown unless other calls establish carrier status.");
        if (missingMeasurements>0) warnings.add(missingMeasurements+" model decisions unresolved and excluded. "
                +"Restore missing annotations before interpreting noncarriers.");
        if (!exclusions.isEmpty()) warnings.add("Excluded samples by first failing condition "+exclusions);
        if (binary) {
            if (cases.cardinality()<100) warnings.add("Under 100 included cases. Verify the study-wide phenotype screen separately.");
            warnings.add("Check LOW_MARGIN and CONSTANT rows. The binary pooling command checks eligibility and information.");
        } else {
            if (!enoughValues) warnings.add("Fewer than 20 distinct complete phenotype values across the supplied groups.");
            if (invalidFits>0) warnings.add(invalidFits+" unavailable coefficients. Check carrier variation and residual degrees of freedom.");
            if (redundant>0) warnings.add(redundant+" fits used a lower rank. Review collinear covariates and batch levels.");
            warnings.add(transform ? "Ranks are computed per usable ancestry and mask. Verify this choice against the trait preprocessing."
                    : "Using supplied values. Verify prior inverse-normal transformation.");
        }
        if (contrasts==0) warnings.add("NO_RESULT. No strata exported. Review exclusions and available genotypes before pooling.");
    }
}

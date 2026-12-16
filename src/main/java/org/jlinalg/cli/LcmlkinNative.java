/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** Native pairwise marginal-likelihood inference for autosomal human SNPs. */
final class LcmlkinNative {
    private LcmlkinNative() {}
    static final String HELP="""
            lcmlkin estimate --vcf FILE[.gz] --out NEW [--likelihood-scale raw|log|phred]
              [--genotype all|best] [--pairs PAIRS.tsv]
              Requires autosomal biallelic A/C/G/T SNPs, diploid GT and three GL (raw/log10) or PL values.
              Pairs TSV: Ind1, Ind2. All fully called people in the VCF determine each site frequency.
              pairs.tsv gives k0, k1, k2, pi_HAT, conventional kinship and fit diagnostics.
            """;
    private static final Set<String> FLAGS=Set.of("vcf","out","likelihood-scale","genotype","pairs");
    private static final class Panel {
        final List<String> names;
        final List<int[]> requested;
        final int[] storeAt;
        final int width;
        final List<Site> sites=new ArrayList<>();
        final Map<String,Long> counts=new LinkedHashMap<>();
        Panel(List<String> names,List<int[]> requested) {
            this.names=names;this.requested=requested;storeAt=new int[names.size()];Arrays.fill(storeAt,-1);
            if(requested==null){for(int i=0;i<names.size();i++)storeAt[i]=i;width=names.size();}
            else {
                int next=0;
                for(int[] pair:requested)for(int i:pair)if(storeAt[i]<0)storeAt[i]=next++;
                width=next;
            }
        }
        void count(String status) {counts.merge(status,1L,Long::sum);}
    }
    private record Site(double p,double[] gl) {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length<2 || Arrays.asList(args).contains("--help")){out.print(HELP);return 0;}
        try{
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),FLAGS);
            return VariantScoreAnalysis.execute("lcmlkin","estimate",options,out,err,
                (dir,manifest,warnings)->analyze(options,dir,manifest,warnings));
        }catch(Exception ex){err.println("FAIL2. "+ex.getMessage()+". See lcmlkin estimate --help.");return 2;}
    }
    private static List<int[]> pairs(List<String> names,Path input) throws IOException {
        if(input==null)return null;
        Map<String,Integer> index=new HashMap<>();
        for(int i=0;i<names.size();i++)index.put(names.get(i),i);
        var data=DelimitedData.read(input);
        if(!data.header().equals(List.of("Ind1","Ind2"))) throw new IOException("Pairs header must be Ind1 and Ind2");
        List<int[]> pairs=new ArrayList<>();Set<Long> seen=new HashSet<>();
        for(String[] row:data.rows()){
            Integer a=index.get(row[0]),b=index.get(row[1]);
            if(a==null || b==null || a.equals(b))throw new IOException("Unknown sample or self-pair in "+input);
            long key=((long)Math.min(a,b)<<32)|Math.max(a,b);
            if(!seen.add(key))throw new IOException("Duplicate pair in "+input);
            pairs.add(new int[]{a,b});
        }
        if(pairs.isEmpty()) throw new IOException("Pairs list is empty");
        return pairs;
    }
    /** Store a per-person scaled triplet. A missing component masks the whole person at the site. */
    private static void likelihood(String field,String scale,double[] target,int off) throws IOException {
        if(field.equals(".")){target[off]=Double.NaN;return;}
        String[] parts=field.split(",",-1);
        if(parts.length!=3)throw new IOException("Expected three genotype likelihoods for a called autosomal diploid GT");
        boolean phred=scale.equals("phred"),raw=scale.equals("raw");
        for(int i=0;i<3;i++){
            if(parts[i].equals(".")){target[off]=Double.NaN;return;}
            double x=Double.parseDouble(parts[i]);
            if(!Double.isFinite(x) || raw && x<0){target[off]=Double.NaN;return;}
            target[off+i]=phred?-x/10:x;
        }
        double max=Math.max(target[off],Math.max(target[off+1],target[off+2]));
        if(raw && max==0)return;
        for(int i=0;i<3;i++) target[off+i]=raw?target[off+i]/max:Math.pow(10,target[off+i]-max);
    }
    private static boolean autosome(String c) {
        String s=c.startsWith("chr")?c.substring(3):c;
        return s.length()<=2 && !s.isEmpty() && s.chars().allMatch(x->x>='0' && x<='9')
            && s.charAt(0)!='0' && Integer.parseInt(s)<=22;
    }
    private static boolean nucleotide(String allele){return allele.length()==1 && "ACGT".indexOf(allele.charAt(0))>=0;}
    private static Panel load(Path vcf,Path requested,String scale,TableWriter table) throws IOException {
        Panel panel=null;
        try(var reader=FollowupSupport.textReader(vcf)){
            String line;int lineNo=0;
            while((line=reader.readLine())!=null){
                lineNo++;
                if(line.startsWith("##") || line.isBlank())continue;
                String[] f=line.split("\t",-1);
                if(line.startsWith("#CHROM\t")){
                    if(panel!=null || f.length<11 || !f[8].equals("FORMAT"))
                        throw new IOException("Expected one #CHROM header with FORMAT and at least two samples");
                    List<String> names=List.of(Arrays.copyOfRange(f,9,f.length));
                    if(names.stream().anyMatch(String::isBlank)||new HashSet<>(names).size()!=names.size())
                        throw new IOException("VCF sample IDs must be unique and nonempty");
                    panel=new Panel(names,pairs(names,requested));
                }else {
                    if(panel==null || f.length!=9+panel.names.size())throw new IOException("Wrong sample count or missing VCF header at line "+lineNo);
                    try{readSite(panel,f,scale,table);}
                    catch(IOException|IllegalArgumentException ex){throw new IOException("VCF line "+lineNo+" ("+f[0]+":"+f[1]+"): "+ex.getMessage(),ex);}
                }
            }
        }
        if(panel==null)throw new IOException("VCF lacks a #CHROM header");
        return panel;
    }
    private static void readSite(Panel panel,String[] f,String scale,TableWriter table) throws IOException {
        if(Integer.parseInt(f[1])<=0)throw new IOException("Invalid position");
        if(!autosome(f[0]) || !nucleotide(f[3]) || !nucleotide(f[4]) || f[3].equals(f[4])) {
            panel.count("outside-autosomal-biallelic-SNP-scope");return;
        }
        List<String> format=Arrays.asList(f[8].split(":",-1));
        if(new HashSet<>(format).size()!=format.size())throw new IOException("Duplicate FORMAT field");
        int gt=format.indexOf("GT"), field=format.indexOf(scale.equals("phred")?"PL":"GL");
        int called=0,ref=0;
        double[] gl=new double[3*panel.width];Arrays.fill(gl,Double.NaN);
        String status;
        if(gt<0 || field<0)status="missing-FORMAT";
        else{
            for(int i=0;i<panel.names.size();i++){
                String[] sample=f[i+9].split(":",-1);
                if(gt>=sample.length || sample[gt].equals(".") || sample[gt].equals("./.") || sample[gt].equals(".|."))continue;
                String g=sample[gt];
                if(g.length()!=3 || "/|".indexOf(g.charAt(1))<0 || "01".indexOf(g.charAt(0))<0 || "01".indexOf(g.charAt(2))<0)
                    throw new IOException("Expected a fully called diploid 0/1 genotype or a wholly missing GT for "+panel.names.get(i));
                called++;
                ref+=(g.charAt(0)=='0'?1:0)+(g.charAt(2)=='0'?1:0);
                if(panel.storeAt[i]>=0 && field<sample.length) likelihood(sample[field],scale,gl,3*panel.storeAt[i]);
            }
            status=called==0?"all-GT-missing":(ref==0 || ref==2*called?"fixed":"polymorphic");
        }
        // The active source assigns a single-precision allele fraction to a double.
        double p=called==0?Double.NaN:(float)ref/(2*called);
        table.printRecord(f[0],f[1],f[2],f[3],f[4],status.equals("missing-FORMAT")?"NA":Integer.toString(called),
                          Double.isNaN(p)?"NA":Double.toString(p),status);
        panel.count(status);
        if(status.equals("polymorphic"))panel.sites.add(new Site(p,gl));
    }
    private static final double[] ONE_HOT={1,0,0,0,1,0,0,0,1};
    private static long pair(Panel panel,int id1,int id2,boolean best,TableWriter output,Map<String,Long> statuses) throws IOException {
        // Original best-mode tie order follows the VCF column order, even for a reversed requested pair.
        int a=3*panel.storeAt[Math.min(id1,id2)],b=3*panel.storeAt[Math.max(id1,id2)],eligible=0;
        int ties=0;
        var data=new LcmlkinModel.Data(panel.sites.size());
        double[] w=new double[3];
        for(var site:panel.sites){
            double[] gl=site.gl;
            if(Double.isNaN(gl[a]) || Double.isNaN(gl[b]))continue;
            eligible++;
            if(best){
                double maximum=-1;int index=0;boolean tie=false;
                for(int j=0;j<9;j++){
                    double product=gl[a+LcmlkinModel.FIRST[j]]*gl[b+LcmlkinModel.SECOND[j]];
                    if(product>maximum){index=j;maximum=product;tie=false;}
                    else if(product==maximum)tie=true;
                }
                if(maximum==0) continue;
                if(tie)ties++;
                LcmlkinModel.emissions(site.p,ONE_HOT,3*LcmlkinModel.FIRST[index],ONE_HOT,3*LcmlkinModel.SECOND[index],w);
            }else LcmlkinModel.emissions(site.p,gl,a,gl,b,w);
            data.add(w);
        }
        var fit=data.fit();double[] k=fit.coefficients();
        statuses.merge(fit.status(),1L,Long::sum);
        String first=panel.names.get(id1),second=panel.names.get(id2);
        if(k==null)output.printRecord(first,second,"NA","NA","NA","NA",eligible,"NA",data.used,data.informative,fit.status(),"NA");
        else{
            double related=k[1]*0.5+k[2];
            output.printRecord(first,second,k[0],k[1],k[2],related,eligible,related/2,data.used,data.informative,fit.status(),fit.relativeLogLikelihood());
        }
        return ties;
    }
    private static void analyze(Map<String,String> opt,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String scale=opt.getOrDefault("likelihood-scale","raw"), mode=opt.getOrDefault("genotype","all");
        if(!Set.of("raw","log","phred").contains(scale) || !Set.of("all","best").contains(mode))
            throw new IOException("Unknown likelihood scale or genotype mode");
        Path requested=opt.containsKey("pairs")?Path.of(opt.get("pairs")):null;
        Panel panel;
        try(var table=VariantScoreAnalysis.output(out,"sites.tsv","chrom","pos","id","ref","alt","called_samples","ref_frequency","status")){
            panel=load(Path.of(FollowupSupport.required(opt,"vcf")),requested,scale,table);
        }
        Map<String,Long> statuses=new LinkedHashMap<>();long ties=0;
        try(var table=VariantScoreAnalysis.output(out,"pairs.tsv","Ind1","Ind2","k0_hat","k1_hat","k2_hat","pi_HAT","nbSNP","kinship",
                                                 "used_sites","informative_sites","status","relative_log_likelihood")){
            if(panel.requested!=null)for(int[] pair:panel.requested)ties+=pair(panel,pair[0],pair[1],mode.equals("best"),table,statuses);
            else for(int i=0;i<panel.names.size();i++)for(int j=i+1;j<panel.names.size();j++)
                ties+=pair(panel,i,j,mode.equals("best"),table,statuses);
        }
        for(var e:panel.counts.entrySet())if(!e.getKey().equals("polymorphic"))warnings.add("Excluded site records ("+e.getKey()+"): "+e.getValue()+". See sites.tsv for in-scope SNPs.");
        for(String s:List.of("no-usable-sites","no-information","non-identifiable","non-convergence"))
            if(statuses.containsKey(s)) warnings.add(statuses.get(s)+" pair(s) have "+s+" and NA coefficients.");
        if(ties>0)warnings.add(ties+" best-mode pair/site rows had tied maximum genotype likelihood products; source ordering selected the first.");
        manifest.put("likelihood_scale",scale);manifest.put("genotype",mode);manifest.put("vcf_samples",panel.names.size());
        manifest.put("samples_stored_for_pairs",panel.width);manifest.put("site_counts",panel.counts);
        manifest.put("pair_statuses",statuses);manifest.put("best_tied_pair_sites",ties);
    }
}

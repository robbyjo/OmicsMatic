/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class CcGwasNative {
    private CcGwasNative(){}
    private static final Set<String> PARAMS=Set.of("A_name","B_name","K_A1A0","K_A1A0_low","K_A1A0_high","K_B1B0","K_B1B0_low","K_B1B0_high",
            "h2l_A1A0","h2l_B1B0","rg_A1A0_B1B0","intercept_A1A0_B1B0","m","N_A1","N_A0","N_B1","N_B0","N_overlap_A0B0","subtype_data");
    static int run(String[] args,PrintStream out,PrintStream err){
        String op=args.length==0?"":args[0];
        if(args.length<=1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")){
            if(!op.equals("contrast"))out.println("ccgwas analyze --a A.txt[.gz] --b B.txt[.gz] --parameters PARAMETERS.tsv --out NEW. Two-disorder autosomal GWAS with effect-scale QC, OLS/Exact weights, overlap and regional tagging checks.");
            if(!op.equals("analyze"))out.println("ccgwas contrast --input ALIGNED.tsv --out NEW. Apply supplied weights and prevalences to aligned standardized effects, with optional SE and error correlation.");
            return 0;
        }
        try {
            Set<String> allowed=switch(op){
                case "analyze" -> Set.of("a","b","parameters","out");
                case "contrast" -> Set.of("input","out");
                default -> throw new IOException("Unknown CC-GWAS operation "+op);
            };
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("CCGWAS",op,options,out,err,(work,manifest,warnings)->{
                if(op.equals("analyze"))CcGwasScan.run(options,work,manifest,warnings);
                else contrast(file(options,"input"),work,manifest,warnings);
            });
        }catch(Exception ex){err.println("FAIL2. "+ex.getMessage()+". See ccgwas --help.");return 2;}
    }
    private static Map<String,Integer> header(String first, String... required) throws IOException {
        if (first == null) throw new IOException("Empty input table");
        String[] fields = first.split("\\t",-1);
        var indexes = new HashMap<String,Integer>();
        for (int i=0;i<fields.length;i++) {
            if (fields[i].isEmpty() || indexes.put(fields[i],i) != null) throw new IOException("Blank or duplicate table header");
        }
        if (!indexes.keySet().containsAll(List.of(required))) throw new IOException("Required columns: " + String.join(", ",required));
        return indexes;
    }
    static Path file(Map<String,String> op,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(op,key));
        if(!Files.isRegularFile(path))throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+path);
        return path;
    }
    static Map<String,String> parameters(Path path) throws IOException {
        var p=new LinkedHashMap<String,String>();
        try(var br=FollowupSupport.textReader(path)){
            if(!"parameter\tvalue".equals(br.readLine()))throw new IOException("Parameters TSV needs header parameter, value");
            for(String s;(s=br.readLine())!=null;){
                if(s.isBlank())continue;
                String[] fields=s.split("\t",-1);
                if(fields.length!=2 || !PARAMS.contains(fields[0]) || fields[1].isBlank() || p.put(fields[0],fields[1])!=null)
                    throw new IOException("Unknown, blank or duplicate model parameter in "+s);
            }
        }
        return p;
    }
    private static void contrast(Path path,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String[] required={"pair","SNP","A1A0_beta","B1B0_beta","OLS_weight_A","OLS_weight_B","K_A1A0","K_B1B0"};
        String[] optional={"A1A0_se","B1B0_se","error_correlation"};
        long rows=0,effectsOnly=0;
        try(var reader=FollowupSupport.textReader(path);
            var writer=VariantScoreAnalysis.output(work,"contrasts.tsv","pair","SNP","OLS_beta","OLS_se","OLS_pval","Exact_beta","Exact_se","Exact_pval")){
            Map<String,Integer> header=header(reader.readLine(),required);
            int n=0;for(String name:optional)if(header.containsKey(name))n++;
            if(n!=0 && n!=3)throw new IOException("Supply both standard errors and their error correlation together");
            for(String line;(line=reader.readLine())!=null;){
                if(line.isBlank())continue;
                rows++;
                String[] fields=line.split("\t",-1);
                if(fields.length!=header.size())throw new IOException("Inconsistent column count at contrast row "+rows);
                String pair=fields[header.get("pair")], snp=fields[header.get("SNP")];
                if(CcGwasInput.isMissing(pair) || CcGwasInput.isMissing(snp))throw new IOException("Missing pair or SNP ID at contrast row "+rows);
                double[] x=new double[6];
                for(int i=0;i<x.length;i++)x[i]=CcGwasModel.parse(fields[header.get(required[i+2])],required[i+2]);
                var ols=new CcGwasModel.Weights("OLS",x[2],x[3]);
                var exact=CcGwasModel.exact("Exact",CcGwasModel.prevalence(x[4],"K_A1A0"),CcGwasModel.prevalence(x[5],"K_B1B0"));
                int missing=0;
                if(n==3) for(String name:optional) if(CcGwasInput.isMissing(fields[header.get(name)]))missing++;
                if(n==0 || missing==3){
                    effectsOnly++;
                    writer.printRecord(pair,snp,ols.effect(x[0],x[1]),"NA","NA",exact.effect(x[0],x[1]),"NA","NA");
                }else{
                    if(missing!=0)throw new IOException("Partially missing uncertainty for "+pair+" / "+snp);
                    double sa=CcGwasModel.parse(fields[header.get(optional[0])],optional[0]);
                    double sb=CcGwasModel.parse(fields[header.get(optional[1])],optional[1]);
                    double rho=CcGwasModel.parse(fields[header.get(optional[2])],optional[2]);
                    if(sa<=0 || sb<=0 || Math.abs(rho)>=1 || (x[2]==0 && x[3]==0))throw new IOException("Require positive standard errors, |error correlation| < 1 and nonzero OLS weights");
                    var a=ols.apply(x[0],x[1],sa,sb,rho);var b=exact.apply(x[0],x[1],sa,sb,rho);
                    writer.printRecord(pair,snp,a.beta(),a.se(),a.p(),b.beta(),b.se(),b.p());
                }
            }
        }
        if(rows==0)throw new IOException("No standardized effects in the input");
        if(effectsOnly>0)warnings.add(effectsOnly+" rows have effect estimates only. Supply both standard errors and their error correlation to calculate uncertainty.");
        manifest.put("contrast_rows",rows);manifest.put("effect_only_rows",effectsOnly);
    }
}

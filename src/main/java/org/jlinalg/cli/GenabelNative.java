/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

/** Named-data interface to the Gaussian GenABEL polygenic profile. */
final class GenabelNative {
    private GenabelNative() {}
    static final String HELP="""
            genabel polygenic --phenotypes FILE --trait COLUMN (--kinship FILE | --pedigree FILE) --out NEW
              [--covariates age,chip] [--factors chip] [--fix-h2 FRACTION] [--write-inverse true|false]
              [--kinship-format symmetric|genabel-lower]
              Phenotype TSV starts with id. Kinship TSV starts with id and uses named columns of raw kinship phi.
              Pedigree TSV uses id,sire,dam; supply a kinship matrix for monozygotic twins.
              Fits Gaussian maximum likelihood and exports residualY, pgresidualY and grresidualY.
            """;
    private static final Set<String> KEYS=Set.of("phenotypes","trait","kinship","kinship-format","pedigree","out","covariates","factors","fix-h2","write-inverse");
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length<2 || Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),KEYS);
            return VariantScoreAnalysis.execute("genabel","polygenic",o,out,err,(dir,m,w)->analyze(o,dir,m,w));
        } catch(Exception e) {err.println("FAIL2. "+e.getMessage()+". See genabel polygenic --help.");return 2;}
    }
    private static void analyze(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String trait=FollowupSupport.required(o,"trait");
        var d=GenabelData.design(Path.of(FollowupSupport.required(o,"phenotypes")),trait,GenabelData.names(o.get("covariates")),GenabelData.names(o.get("factors")),warnings);
        var model=new GenabelGaussian(GenabelData.relationship(o,d.used()),d.x(),d.y(),warnings);
        var f=model.fit(o.containsKey("fix-h2")?GenabelData.number(o.get("fix-h2"),"fix-h2"):null);
        var r=model.residuals(f);
        try(var t=VariantScoreAnalysis.output(dir,"fit.tsv","n","h2","total_variance","genetic_variance","environmental_variance","minimum")) {
            t.printRecord(d.used().size(),f.h(),f.variance(),f.variance()*f.h(),f.variance()*(1-f.h()),f.minimum());
        }
        try(var t=VariantScoreAnalysis.output(dir,"fixed-effects.tsv","term","estimate")) {
            for(int i=0;i<d.terms().size();i++) t.printRecord(d.terms().get(i),f.beta()[i]);
        }
        try(var t=VariantScoreAnalysis.output(dir,"residuals.tsv","id","measured","residualY","pgresidualY","grresidualY")) {
            int measured=0;
            for(String id:d.ids()) {
                if(measured<d.used().size() && id.equals(d.used().get(measured))) {
                    t.printRecord(id,"TRUE",r.raw()[measured],r.environmental()[measured],r.grammarPlus()[measured]);measured++;
                } else t.printRecord(id,"FALSE","NA","NA","NA");
            }
        }
        if(FollowupSupport.bool(o,"write-inverse",false)) {
            var header=new ArrayList<String>();header.add("id");header.addAll(d.used());
            var inverse=model.inverse(f);
            try(var t=VariantScoreAnalysis.output(dir,"inverse.tsv",header.toArray(String[]::new))) {
                for(int i=0;i<d.used().size();i++) {
                    Object[] row=new Object[header.size()];row[0]=d.used().get(i);
                    for(int j=0;j<d.used().size();j++) row[j+1]=inverse.getEntry(i,j);
                    t.printRecord(row);
                }
            }
        }
        manifest.put("source_model","GenABEL 1.8-0 polygenic gaussian polylik_eigen");manifest.put("trait",trait);
        manifest.put("all_rows",d.ids().size());manifest.put("complete_rows",d.used().size());manifest.put("fixed_terms",d.terms());
        manifest.put("variance_fit","Gaussian profile maximum likelihood");
    }
}

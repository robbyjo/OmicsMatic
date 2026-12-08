/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class NumbatPosterior {
    private static final String[] GENOTYPES={"l11","l20","l10","l21","l31","l22","l00"};
    private static final String[] STATES={"neu","loh","del","amp","bamp","bdel"};
    private static final String[] MLE={"neu","loh","del","amp","amp","bamp"};
    private static final String[] PRIORS={"prior_loh","prior_amp","prior_del","prior_bamp","prior_bdel"};

    static void run(Map<String,String> opt,Path work, Map<String,Object> manifest,List<String> warnings) throws IOException {
        long rows=0, impossible=0;
        try (var in=new NumbatTable(ExpansionHunterCli.input(opt,"input",manifest),"cell","seg");
             var out=VariantScoreAnalysis.output(work,"posterior.tsv","cell","seg","Z_amp","Z_loh","Z_del","Z_bamp",
                     "Z_bdel","Z_n","Z","Z_cnv","p_amp","p_neu","p_del","p_loh","p_bamp","p_bdel","logBF","p_cnv","p_n",
                     "cnv_state_mle","cnv_state_map")) {
            in.require(PRIORS);
            boolean split=!in.has(GENOTYPES[0]);
            for (String gt:GENOTYPES) {
                if (split) in.require(gt+"_x",gt+"_y"); else in.require(gt);
            }
            for (CSVRecord row; (row=in.next())!=null;) {
                double[] l=new double[7];
                for (int i=0;i<l.length;i++) {
                    String gt=GENOTYPES[i];
                    l[i]=split ? modality(row,gt+"_x")+modality(row,gt+"_y") : NumbatTable.numeric(row.get(gt),gt,true);
                }
                double[] prior=new double[5];
                for (int i=0;i<prior.length;i++) {
                    double value=NumbatTable.numeric(row.get(PRIORS[i]),PRIORS[i],false);
                    if (value<0 || value>1) throw new IOException(PRIORS[i]+" must be in [0,1]");
                    prior[i]=value;
                }
                double[] z={l[0]+Math.log(0.5),l[1]+Math.log(prior[0]/2),l[2]+Math.log(prior[2]/2),
                        NumbatTable.logAdd(l[3],l[4])+Math.log(prior[1]/4),l[5]+Math.log(prior[3]/2),l[6]+Math.log(prior[4]/2)};
                double cnv=NumbatTable.logSum(z[1],z[2],z[3],z[4],z[5]);
                double total=NumbatTable.logAdd(z[0],cnv);
                double[] p=Arrays.stream(z).map(v->Math.exp(v-total)).toArray();
                // The source reports bdel probability but excludes bdel from the two categorical calls.
                String map=total==Double.NEGATIVE_INFINITY ? "NA" : STATES[max(p,5)];
                if (total==Double.NEGATIVE_INFINITY) impossible++;
                out.printRecord(row.get("cell"),row.get("seg"),z[3],z[1],z[2],z[4],z[5],z[0],total,cnv,
                        p[3],p[0],p[2],p[1],p[4],p[5],cnv-z[0],Math.exp(cnv-total),p[0],MLE[max(l,6)],map);
                rows++;
            }
            manifest.put("input_likelihoods",split?"expression_plus_allele":"combined");
        }
        manifest.put("cell_segment_rows",rows);
        if (impossible>0) warnings.add(impossible+" rows have zero probability under all genotypes. Their posteriors are undefined.");
        if (rows==0) warnings.add("No cell-segment rows were supplied.");
    }
    private static double modality(CSVRecord row,String field) throws IOException {
        String v=row.get(field);
        return NumbatTable.missing(v)?0:NumbatTable.numeric(v,field,true);
    }
    static int max(double[] v,int length) {
        int best=0;
        for (int i=1;i<length;i++) if (v[i]>v[best]) best=i;
        return best;
    }
}

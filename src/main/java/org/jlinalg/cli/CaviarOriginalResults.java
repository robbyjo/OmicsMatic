/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;

/** Validate the entire original source result before publishing any scientific tables. */
final class CaviarOriginalResults {
    private CaviarOriginalResults() {}
    static void summarize(Path directory,List<String> ids,int cap,double rho,double gamma,List<String> warnings) throws IOException {
        Path original=directory.resolve("original");
        for (String suffix:List.of("_post","_set","_hist",".log")) {
            Path file=original.resolve("caviar"+suffix);
            if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Incomplete original output "+file.getFileName());
        }
        var selected=new HashSet<String>();
        int previous=-1;
        var positions=new java.util.HashMap<String,Integer>();
        for (int i=0;i<ids.size();i++) positions.put(ids.get(i),i);
        for (String line:Files.readAllLines(original.resolve("caviar_set"))) {
            String id=line.strip();Integer position=positions.get(id);
            if (position==null || !selected.add(id) || position<=previous)
                throw new IOException("Unknown, duplicate or out-of-order original credible-set variant: "+id);
            previous=position;
        }
        if (selected.isEmpty()) throw new IOException("Original credible set contains no variants.");
        double total=0, mass=0, sumMarginal=0, minSelected=1, maxOutside=0;
        double[] weights=new double[ids.size()],marginals=new double[ids.size()];
        try (var in=Files.newBufferedReader(original.resolve("caviar_post"))) {
            String line=in.readLine();
            if (List.of(FinemapTables.fields(line)).equals(List.of("SNP_ID","Prob_in_pCausalSet","Causal_Post._Prob."))) line=in.readLine();
            for (int i=0;i<ids.size();i++) {
                String[] row=FinemapTables.fields(line);String id=ids.get(i);
                if (row.length!=3 || !row[0].equals(id)) throw new IOException("Original posterior is incomplete or misaligned at "+id);
                double w=FinemapTables.probability(row[1]),m=FinemapTables.probability(row[2]);
                total+=w;sumMarginal+=m;weights[i]=w;marginals[i]=m;
                if (selected.contains(id)) {mass+=w;minSelected=Math.min(minSelected,w);}
                else maxOutside=Math.max(maxOutside,w);
                line=in.readLine();
            }
            if (line!=null) throw new IOException("Extra rows in original posterior.");
        }
        double tolerance=1.1e-5;
        if (Math.abs(total-1)>tolerance || sumMarginal<=0 || sumMarginal>cap+tolerance)
            throw new IOException("Invalid original normalized posterior or total causal probability.");
        if (mass+tolerance<rho || mass-minSelected>rho+tolerance || minSelected+tolerance<maxOutside)
            throw new IOException("Original selected IDs disagree with the reported cumulative set weights.");
        String[] hist=FinemapTables.fields(Files.readString(original.resolve("caviar_hist")));
        if (hist.length!=cap+1) throw new IOException("Incomplete original causal-count histogram.");
        double[] probabilities=new double[hist.length];double totalHist=0, expectation=0;
        for (int i=0;i<hist.length;i++) {
            probabilities[i]=FinemapTables.probability(hist[i]);
            totalHist+=probabilities[i];expectation+=i*probabilities[i];
        }
        if (Math.abs(totalHist-1)>tolerance || Math.abs(sumMarginal-expectation)>tolerance*Math.max(1,expectation))
            throw new IOException("Original causal-count histogram and marginal probabilities disagree. Histogram sum="+totalHist+", expected count="+expectation+", marginal sum="+sumMarginal+".");
        String[] likelihood=FinemapTables.fields(Files.readString(original.resolve("caviar.log")));
        if (likelihood.length!=1) throw new IOException("Expected one original model evidence value.");
        double evidence=switch (likelihood[0].toLowerCase(java.util.Locale.ROOT)) {
            case "inf","+inf","infinity","+infinity" -> Double.POSITIVE_INFINITY;
            default -> Double.parseDouble(likelihood[0]);
        };
        if (Double.isNaN(evidence) || evidence<0) throw new IOException("Invalid original model evidence.");
        if (evidence==0 || !Double.isFinite(evidence))
            warnings.add("The original evidence in caviar.log is outside the floating-point reporting range. The finite posterior, credible set and count histogram passed separate checks.");
        try (var out=Files.newBufferedWriter(directory.resolve("posterior.tsv"));var set=Files.newBufferedWriter(directory.resolve("credible-set.tsv"))) {
            out.write("rsid\tset_weight\tcausal_posterior\tselected\n");set.write("rsid\n");
            for (int i=0;i<ids.size();i++) {
                String id=ids.get(i);
                out.write(id+"\t"+weights[i]+"\t"+marginals[i]+"\t"+selected.contains(id)+"\n");
                if (selected.contains(id)) set.write(id+"\n");
            }
        }
        try (var out=Files.newBufferedWriter(directory.resolve("count-histogram.tsv"))) {
            out.write("causal_count\tposterior\n");
            for (int i=0;i<hist.length;i++) out.write(i+"\t"+probabilities[i]+"\n");
        }
        Files.writeString(directory.resolve("summary.tsv"),"variants\tmax_causal\trho\tgamma\tcredible_set_size\tselected_set_weight\n"
                +ids.size()+"\t"+cap+"\t"+rho+"\t"+gamma+"\t"+selected.size()+"\t"+mass+"\n");
    }
}

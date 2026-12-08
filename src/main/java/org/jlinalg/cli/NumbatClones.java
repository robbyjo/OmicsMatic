/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class NumbatClones {
    private record Clone(int id,String genotype,String compartment,Set<String> segments) {}
    private static List<Clone> readClones(Path path) throws IOException {
        var clones=new TreeMap<Integer,Clone>();
        try (var in=new NumbatTable(path,"clone","GT","compartment")) {
            for (CSVRecord row; (row=in.next())!=null;) {
                int id=Math.toIntExact(NumbatTable.count(row,"clone"));
                String gt=row.get("GT"), compartment=row.get("compartment");
                if (id==0 || NumbatTable.missing(compartment)) throw new IOException("Invalid clone or compartment");
                Set<String> segments=gt.isEmpty()?Set.of():Set.of(gt.split(",",-1));
                var clone=new Clone(id,gt,compartment,segments);
                var old=clones.putIfAbsent(id,clone);
                if (old!=null && !old.equals(clone)) throw new IOException("Inconsistent tree genotype or compartment for clone "+id);
            }
        }
        if (clones.isEmpty()) throw new IOException("Tree has no clones");
        if (clones.firstKey()>1) clones.put(1,new Clone(1,"","normal",Set.of()));
        if (clones.lastKey()!=clones.size()) throw new IOException("Use consecutive clone IDs starting at one for the source's positional GT lookup");
        return List.copyOf(clones.values());
    }
    private static void readModality(Path path,int mode,List<Clone> clones,Set<String> segments,
                                     Map<String,double[][]> byCell) throws IOException {
        try (var in=new NumbatTable(path,"cell","seg","cnv_state","Z_cnv","Z_n")) {
            for (CSVRecord row; (row=in.next())!=null;) {
                String seg=row.get("seg"),state=row.get("cnv_state");
                if (!segments.contains(seg) || state.equals("neu") || NumbatTable.missing(state)) continue;
                String cell=row.get("cell");
                if (NumbatTable.missing(cell)) throw new IOException("Missing cell ID at input row "+row.getRecordNumber());
                double zCnv=evidence(row,"Z_cnv"),zNormal=evidence(row,"Z_n");
                double[] likelihood=byCell.computeIfAbsent(cell,k->new double[2][clones.size()])[mode];
                for (int i=0;i<clones.size();i++) likelihood[i]+=clones.get(i).segments.contains(seg)?zCnv:zNormal;
            }
        }
    }
    private static double evidence(CSVRecord row,String column) throws IOException {
        return NumbatTable.missing(row.get(column))?Double.NaN:NumbatTable.numeric(row.get(column),column,true);
    }
    static void run(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        List<Clone> clones=readClones(ExpansionHunterCli.input(opt,"clones",manifest));
        int n=clones.size();
        long genotypes=clones.stream().map(Clone::genotype).distinct().count();
        var segments=new HashSet<String>();
        clones.forEach(c->segments.addAll(c.segments));
        if (genotypes<2 && !segments.isEmpty()) throw new IOException("A tumor genotype requires a distinct normal genotype");
        var byCell=new TreeMap<String,double[][]>();
        readModality(ExpansionHunterCli.input(opt,"expression",manifest),0,clones,segments,byCell);
        readModality(ExpansionHunterCli.input(opt,"alleles",manifest),1,clones,segments,byCell);
        int undefined=0;
        try (var out=VariantScoreAnalysis.output(work,"clones.tsv","cell","clone","GT","compartment","p","p_x","p_y");
             var cells=VariantScoreAnalysis.output(work,"cells.tsv","cell","clone_opt","GT_opt","p_opt","p_cnv","p_cnv_x","p_cnv_y","compartment_opt")) {
            for (var entry:byCell.entrySet()) {
                String cell=entry.getKey();
                double[][] likelihood=entry.getValue(),probability=new double[3][n];
                for (int i=0;i<n;i++) {
                    double prior=Math.log(clones.get(i).genotype.isEmpty()?0.5:0.5/(genotypes-1));
                    // R sums each modality first, then replaces its missing sum with zero.
                    double x=Double.isNaN(likelihood[0][i])?0:likelihood[0][i];
                    double y=Double.isNaN(likelihood[1][i])?0:likelihood[1][i];
                    probability[0][i]=prior+x+y; probability[1][i]=prior+x; probability[2][i]=prior+y;
                }
                double[] tumor=new double[3];
                for (int m=0;m<3;m++) {
                    double norm=NumbatTable.logSum(probability[m]);
                    for (int i=0;i<n;i++) {
                        probability[m][i]=Math.exp(probability[m][i]-norm);
                        if (clones.get(i).compartment.equals("tumor")) tumor[m]+=probability[m][i];
                    }
                }
                for (int i=0;i<n;i++) {
                    Clone c=clones.get(i);
                    out.printRecord(cell,c.id,c.genotype,c.compartment,probability[0][i],probability[1][i],probability[2][i]);
                }
                int best=NumbatPosterior.max(probability[0],n);
                Clone c=clones.get(best);
                if (Double.isNaN(probability[0][best])) {
                    undefined++; cells.printRecord(cell,"NA","NA","NA",tumor[0],tumor[1],tumor[2],"NA");
                } else cells.printRecord(cell,c.id,c.genotype,probability[0][best],tumor[0],tumor[1],tumor[2],tumor[0]>0.5?"tumor":"normal");
            }
        }
        manifest.put("cells_with_tree_segment_evidence",byCell.size()); manifest.put("clones",n);
        if (byCell.isEmpty()) warnings.add("No cells had nonneutral evidence for a segment in the clone tree.");
        if (undefined>0) warnings.add(undefined+" cells have undefined joint clone posteriors.");
    }
}

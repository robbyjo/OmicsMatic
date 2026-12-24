/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.compress.archivers.tar.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Lead selection shared by the tissue regressions and the authors' Zenodo summary files. */
final class RetentionLeads {
    static final int FLANK=200_000;
    private static final String[] COLUMNS={"intron","variant","p","log_p","maf","distance","below_cutoff",
            "minimum_p_ties","valid","rejected","status"};
    final String id;
    final long center2;
    long rejected,valid,ties,distance2;
    String best;
    double p,logP,maf;

    RetentionLeads(String id,int start,int end) {
        this.id=id;
        center2=(long)start+end;
    }

    static TableWriter openLeads(Path dir) throws IOException {
        return output(dir,"leads.tsv",COLUMNS);
    }

    void observe(String variant,int pos,double value,double log,double frequency) {
        valid++;
        long d=Math.abs(2L*pos-center2);
        if (best!=null && log>logP) return;
        if (best!=null && log==logP) {
            ties++;
            if (d>distance2 || (d==distance2 && variant.compareTo(best)>=0)) return;
        } else ties=1;
        best=variant;
        p=value;
        logP=log;
        maf=frequency;
        distance2=d;
    }

    void write(TableWriter w) throws IOException {
        if (best==null) {
            w.printRecord(id,"NA","NA","NA","NA","NA","NA",0,0,rejected,rejected>0?"no_valid_test":"no_tests");
        } else {
            w.printRecord(id,best,p,logP,maf,distance2/2.0,p<=1e-5,ties,valid,rejected,rejected>0?"partial":"ok");
        }
    }

    // Archive names label rows only. Never extract archive entries or treat their names as paths.
    static void zenodo(Pin pin,Path dir,Map<String,Object> log,List<String> warnings) throws IOException {
        var seen=new HashSet<String>();
        long accepted=0,rejections=0,empty=0,tied=0,partial=0,edge=0,indels=0,zero=0;
        String tissue=null;
        try (var tar=new TarArchiveInputStream(new BufferedInputStream(
                    new GZIPInputStream(Files.newInputStream(pin.path()),131072),131072));
             var leads=openLeads(dir);
             var bad=output(dir,"rejected.tsv","intron","row","reason","original")) {
            for (TarArchiveEntry e;(e=tar.getNextEntry())!=null;) {
                if (e.isDirectory()) continue;
                if (!e.isFile() || e.isLink() || e.isSymbolicLink() || !tar.canReadEntryData(e))
                    throw new IOException("Unexpected Zenodo archive member type");
                String[] path=e.getName().split("/",-1);
                if (path[path.length-1].equals("README")) continue;
                if (path.length!=3 || !path[0].matches("[a-zA-Z0-9_-]+") ||
                        !path[1].matches("chr([1-9][0-9]?|X|Y)"))
                    throw new IOException("Expected P193 tissue/chr/intron archive layout");
                if (tissue==null) tissue=path[0];
                if (!tissue.equals(path[0])) throw new IOException("Expected one tissue per archive");
                String id=path[2];
                String[] k=id.split("_",-1);
                if (k.length!=4 || !k[0].equals(path[1]) || !k[3].matches("[+-](,[+-])*") || !seen.add(id))
                    throw new IOException("Invalid or repeated archive intron "+id);
                int start=positive(k[1],"intron start"),end=positive(k[2],"intron end");
                if (end<start) throw new IOException("Reversed coordinates for "+id);
                var lead=new RetentionLeads(id,start,end);
                // TarArchiveInputStream returns EOF at each member. Closing this reader would close the archive.
                var reader=new BufferedReader(new InputStreamReader(tar,StandardCharsets.UTF_8));
                long index=0;
                for (String row;(row=reader.readLine())!=null;) {
                    index++;
                    int tab=row.indexOf('\t'),last=row.lastIndexOf('\t');
                    String reason=null;
                    if (tab<1 || last==tab || row.indexOf('\t',tab+1)!=last) reason="column_count";
                    else {
                        String v=row.substring(0,tab);
                        int first=v.indexOf('_'),second=v.indexOf('_',first+1);
                        int third=v.indexOf('_',second+1),fourth=v.indexOf('_',third+1);
                        if (first<0 || second<=first+1 || third<=second+1 || fourth<=third+1 ||
                                !v.substring(0,first).equals(k[0]) || !v.substring(fourth).equals("_b38"))
                            reason="variant_id";
                        else {
                            try {
                                int pos=Integer.parseInt(v,first+1,second,10);
                                double p=Double.parseDouble(row.substring(tab+1,last).trim());
                                double maf=Double.parseDouble(row.substring(last+1).trim());
                                if (!(p>=0 && p<=1)) reason="invalid_p";
                                else if (!(maf>=.05 && maf<=.5)) reason="invalid_or_low_maf";
                                else if (pos<=0 || Math.abs(pos-lead.center2/2)>FLANK) reason="outside_window";
                                else {
                                    if (2L*pos-lead.center2 < -2L*FLANK) edge++;
                                    if (third-second!=2 || fourth-third!=2) indels++;
                                    if (p==0) zero++;
                                    lead.observe(v,pos,p,Math.log(p),maf);
                                }
                            } catch (NumberFormatException ex) { reason="non_numeric"; }
                        }
                    }
                    if (reason!=null) {
                        lead.rejected++;
                        bad.printRecord(id,index,reason,row);
                    }
                }
                lead.write(leads);
                accepted+=lead.valid;
                rejections+=lead.rejected;
                if (index==0) empty++;
                if (lead.ties>1) tied++;
                if (lead.rejected>0) partial++;
            }
        }
        if (seen.isEmpty()) throw new IOException("No intron summaries in archive");
        log.put("tissue",tissue);log.put("introns",seen.size());log.put("accepted_rows",accepted);
        log.put("rejected_rows",rejections);log.put("affected_introns",partial);
        log.put("empty_files",empty);log.put("tied_introns",tied);log.put("non_snv_rows",indels);
        log.put("floor_midpoint_edge_rows",edge);log.put("zero_p_rows",zero);
        warnings.add("Zenodo summary replay only. Kept "+indels+" non-SNV rows and "+edge+
                " left-edge rows using the integer midpoint. Ties in "+tied+" introns use exact midpoint distance then variant ID.");
        if (zero>0) warnings.add(zero+" printed zero p-values. Their log_p is -Infinity. The unrounded order is unknown.");
        if (empty>0) warnings.add(empty+" empty intron files. No association can be inferred for them.");
        if (rejections>0) warnings.add("Review rejected.tsv. "+rejections+" excluded rows affect "+partial+
                " introns. Partial leads are provisional. Obtain corrected summary records before interpreting them.");
    }
}

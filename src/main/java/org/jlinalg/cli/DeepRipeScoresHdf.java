/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import java.io.*;
import java.lang.reflect.Array;
import java.nio.file.*;
import java.util.*;

/** The faatpipe HDF5 writer stores allele predictions and the signed difference independently. */
final class DeepRipeScoresHdf {
    private DeepRipeScoresHdf() {}
    static String read(Path path,Map<String,String> opts,DeepRipeScores.Output out,List<String> warnings) throws IOException {
        String name=path.getFileName().toString();
        String inferred=name.startsWith("plus_")?"+":name.startsWith("minus_")?"-":"";
        String strand=opts.getOrDefault("strand",inferred);
        if(!(strand.equals("+")||strand.equals("-")) || (!inferred.isEmpty() && !inferred.equals(strand)))
            throw new IOException("The HDF5 source strand must be + or - and agree with a plus_/minus_ filename");
        Path ids=Path.of(FollowupSupport.required(opts,"variant-ids"));
        double cutoff=DeepRipeScores.parseScore(opts.get("min-variant-max-abs"));
        if(opts.containsKey("min-variant-max-abs") && !(cutoff>=0 && cutoff<=1))
            throw new IOException("--min-variant-max-abs must be finite between 0 and 1");
        try(HdfFile h=new HdfFile(path.toFile());BufferedReader names=DeepRipeScores.reader(ids)) {
            Dataset ref=h.getDatasetByPath("/refscore"),delta=h.getDatasetByPath("/diffscore");
            Dataset alt=h.getChildren().containsKey("altscore")?h.getDatasetByPath("/altscore"):null;
            int[] dims=delta.getDimensions();
            if(dims.length!=2 || !Arrays.equals(ref.getDimensions(),dims) || (alt!=null && !Arrays.equals(alt.getDimensions(),dims)))
                throw new IOException("refscore, diffscore and available altscore must have the same variant-by-label dimensions");
            Object labels=h.getDatasetByPath("/labels").getDataFlat();
            if(Array.getLength(labels)!=dims[1])throw new IOException("HDF5 labels and score columns differ");
            var chosen=new LinkedHashMap<Integer,DeepRipeScores.Feature>();
            for(int j=0;j<dims[1];j++){
                String label=String.valueOf(Array.get(labels,j));
                String family=label.endsWith("_hepg2")?"eclip_hg2":label.endsWith("_k562")?"eclip_k5":"parclip";
                String rbp=family.equals("parclip")?label:label.substring(0,label.lastIndexOf('_'));
                var f=DeepRipeScores.feature(rbp,family,label,strand);
                if(out.want(f))chosen.put(j,f);
            }
            if(alt==null)warnings.add("The source contains independently rounded refscore and diffscore arrays. Absolute alternate-allele predictions are unavailable.");
            for(int i=0;i<dims[0];i+=1024) {
                int n=Math.min(1024,dims[0]-i);
                var sites=new DeepRipeScores.Site[n];
                boolean any=false;
                for(int r=0;r<n;r++) {
                    String id=names.readLine();
                    if(id==null)throw new IOException("Ordered variant ID list ends before HDF5 row "+(i+r+1));
                    var site=site(id,strand);
                    if(out.site(site)) {sites[r]=site;any=true;}
                }
                if(!any || chosen.isEmpty())continue;
                long[] origin={i,0};int[] shape={n,dims[1]};
                Object rs=ref.getDataFlat(origin,shape),ds=delta.getDataFlat(origin,shape),as=alt==null?null:alt.getDataFlat(origin,shape);
                for(int r=0;r<n;r++){
                    if(sites[r]==null)continue;
                    int off=r*dims[1];
                    if(!Double.isNaN(cutoff)){
                        boolean pass=false;
                        for(int j=0;j<dims[1];j++)if(Math.abs(Array.getDouble(ds,off+j))>=cutoff){pass=true;break;}
                        if(!pass)continue;
                    }
                    for(var item:chosen.entrySet()) {
                        int index=off+item.getKey();
                        out.write(sites[r],item.getValue(),Array.getDouble(rs,index),as==null?Double.NaN:Array.getDouble(as,index),Array.getDouble(ds,index));
                    }
                }
            }
            if(names.readLine()!=null)throw new IOException("Ordered variant ID list has more rows than the HDF5 score matrix");
        }
        return "faatpipe strand-specific HDF5";
    }
    static DeepRipeScores.Site site(String id,String strand) throws IOException {
        String[] fields=id.split(":",-1);
        if(fields.length!=4 || fields[0].isEmpty() || fields[2].isEmpty() || fields[3].isEmpty())
            throw new IOException("Expected CHROM:POS:REF:ALT or CHROM:POS:I/D:LENGTH in the ordered HDF5 ID file, found "+id);
        boolean encoded=(fields[2].equals("I")||fields[2].equals("D")) && fields[3].matches("[0-9]+");
        return new DeepRipeScores.Site(id,fields[0],DeepRipeScores.position(fields[1]),
                encoded?"":fields[2],encoded?"":fields[3],encoded?"encoded_indel":DeepRipeScores.truth(fields[2],fields[3]),strand);
    }
}

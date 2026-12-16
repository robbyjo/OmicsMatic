/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

final class VistosegRefine {
    static final Set<String> OPTIONS=Set.of("image","labels","cluster","out");
    static final String HELP="""
            vistoseg refine --image ORIGINAL_RGB --labels clusters.tif --cluster M --out NEW
              Apply the source global Otsu rule to the selected cluster's original luminance.
              nuclei-mask.tif is binary (0/255); nuclei-rgb.tif is its original-color display.
            """;
    record Result(byte[] mask,long selected,long zero,long retained,double lo,double hi,double threshold) {}
    private VistosegRefine() {}
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path input=Path.of(FollowupSupport.required(opts,"image")),labelFile=Path.of(FollowupSupport.required(opts,"labels"));
        FollowupSupport.required(opts,"cluster");int chosen=FollowupSupport.integer(opts,"cluster",1,1,65535);
        var img=VistosegColors.rgb(input);var labels=VistosegColors.read(labelFile);
        var raster=labels.getRaster();
        if(labels.getWidth()!=img.width() || labels.getHeight()!=img.height() || raster.getNumBands()!=1 ||
                (raster.getTransferType()!=java.awt.image.DataBuffer.TYPE_BYTE && raster.getTransferType()!=java.awt.image.DataBuffer.TYPE_USHORT))
            throw new IOException("Supply unsigned single-channel integer cluster labels matching the original image dimensions");
        byte[] selected=new byte[img.pixels().length];
        int[] row=new int[img.width()];
        for(int y=0;y<img.height();y++) {
            raster.getSamples(0,y,img.width(),1,0,row);
            for(int x=0;x<img.width();x++) if(row[x]==chosen) selected[y*img.width()+x]=(byte)255;
        }
        labels.flush();
        var fit=refine(img,selected);
        VistosegColors.writeGray(dir.resolve("nuclei-mask.tif"),img.width(),img.height(),fit.mask());
        VistosegColors.writeMasked(dir.resolve("nuclei-rgb.tif"),img,fit.mask(),255);
        try(var tab=VariantScoreAnalysis.output(dir,"refinement.tsv","cluster","selected_pixels","rescaled_zero_pixels","retained_dark_pixels","l_min","l_max","normalized_otsu_threshold")) {
            tab.printRecord(chosen,fit.selected(),fit.zero(),fit.retained(),fit.lo(),fit.hi(),fit.threshold());
        }
        if(fit.zero()>0) warnings.add("The chosen cluster contains "+fit.zero()+" rescaled zero pixels. The upstream nonzeros/find indexing was preserved in MATLAB column-major order.");
        if(fit.retained()==0) warnings.add("The selected cluster retains zero dark pixels. Inspect the original image and cluster previews.");
        manifest.put("rgb_sha256",FollowupSupport.hash(input));manifest.put("labels_sha256",FollowupSupport.hash(labelFile));
    }
    static Result refine(VistosegColors.RGB img,byte[] selected) throws IOException {
        long n=0;double lo=Double.POSITIVE_INFINITY,hi=0;
        for(int i=0;i<selected.length;i++) if(selected[i]!=0) {
            double l=VistosegColors.luminance(img.pixels()[i]);lo=Math.min(lo,l);hi=Math.max(hi,l);n++;
        }
        if(n==0) throw new IOException("The requested cluster label has no pixels. Inspect clusters.tsv and choose a present label");
        if(n<selected.length) lo=0;
        if(!(hi>lo)) throw new IOException("Masked original luminance is constant. Inspect the selected cluster and source RGB");
        long[] histogram=new long[256];long nonzero=0;
        for(int i=0;i<selected.length;i++) if(selected[i]!=0) {
            double normalized=(VistosegColors.luminance(img.pixels()[i])-lo)/(hi-lo);
            if(normalized>0) {histogram[(int)Math.round(255*normalized)]++;nonzero++;}
        }
        double threshold=otsu(histogram);byte[] mask=selected.clone();long retained=n;
        int pointer=0,w=img.width(),h=img.height();
        for(int x=0;x<w;x++) for(int y=0;y<h;y++) {
            int i=y*w+x;
            if(selected[i]==0) continue;
            double v=(VistosegColors.luminance(img.pixels()[i])-lo)/(hi-lo);
            if(v<=0) continue;
            int at=i;
            if(nonzero!=n) {
                while(selected[(pointer%h)*w+(pointer/h)]==0) pointer++;
                at=(pointer%h)*w+(pointer/h);pointer++;
            }
            if(v>threshold) {mask[at]=0;retained--;}
        }
        return new Result(mask,n,n-nonzero,retained,lo,hi,threshold);
    }
    static double otsu(long[] hist) {
        double total=0,sum=0;
        for(int i=0;i<hist.length;i++){total+=hist[i];sum+=hist[i]*i;}
        double left=0,leftSum=0,best=-1;int ties=0,sumTied=0;
        for(int i=0;i<255;i++) {
            left+=hist[i];leftSum+=i*(double)hist[i];
            if(left==0||left==total) continue;
            double num=sum*left-total*leftSum;
            double score=num*num/(left*(total-left));
            if(score>best){best=score;ties=1;sumTied=i;}
            else if(score==best){ties++;sumTied+=i;}
        }
        return ties==0 ? 0 : sumTied/(255.0*ties);
    }
}

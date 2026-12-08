/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.ibis.IbisBed;
import org.jlinalg.ibis.IbisDetector;
import java.io.*;
import java.nio.file.*;
import java.text.*;
import java.util.*;

final class IbisNative {
    private IbisNative() {}
    static final String HELP="""
        ibis detect --bfile PREFIX --out NEW [--ibd2 false] [--hbd false]
          [--min-cm 7] [--min-markers 436] [--error-rate 0.004]
          [--min-cm2 2] [--min-markers2 186] [--error-rate2 0.008]
          [--min-cm-hbd 3] [--min-markers-hbd 186] [--error-rate-hbd 0.008]
          [--max-gap-cm 100000] [--no-convert false] [--family-ids false] [--chromosome NAME]
          Emits segments.tsv and optional hbd.tsv from unphased diploid SNP-major PLINK BED, BIM, FAM.
        """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("out","bfile","ibd2","hbd",
                    "min-cm","min-markers","error-rate","min-cm2","min-markers2","error-rate2","min-cm-hbd",
                    "min-markers-hbd","error-rate-hbd","max-gap-cm","no-convert","family-ids","chromosome"));
            int[] code={0};
            FollowupSupport.transaction(o,"ibis-detect",(dir,manifest)->{
                var warnings=new ArrayList<String>();
                Path stage=Files.createDirectory(dir.resolve("work"));var moved=new ArrayList<Path>();
                try {
                    execute(o,stage,warnings,manifest);
                    try(var paths=Files.list(stage)){
                        for(Path path:paths.toList())moved.add(Files.move(path,dir.resolve(path.getFileName())));
                    }
                } catch(NoSuchFileException e) {
                    code[0]=3;warnings.add("SKIP3. "+e.getMessage()+". Supply the matching FAM, BIM and SNP-major BED and rerun with a fresh --out.");
                } catch(Exception e) {
                    code[0]=2;warnings.add("FAIL2. "+e.getMessage()+". Check sample identifiers, genetic map, genotype dimensions and thresholds. Retry with a fresh --out.");
                } finally {
                    if(code[0]!=0)for(Path path:moved)Files.deleteIfExists(path);
                    FollowupSupport.removeTree(stage);
                }
                manifest.put("analysis_status",code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings");
                manifest.put("warnings",warnings);Files.write(dir.resolve("WARNINGS.txt"),warnings);
                for(String w:warnings)err.println("WARNING: "+w);
            });
            if(code[0]==0)out.println("IBIS genetic segment analysis complete.");
            return code[0];
        } catch(Exception e){err.println("FAIL2. "+e.getMessage()+" Provide valid options and a fresh --out.");return 2;}
    }
    private static IbisDetector.Threshold threshold(Map<String,String> o,String suffix,int m,float l,float e) {
        return new IbisDetector.Threshold(FollowupSupport.integer(o,"min-markers"+suffix,m,1,Integer.MAX_VALUE),
                (float)FollowupSupport.number(o,"min-cm"+suffix,l),(float)FollowupSupport.number(o,"error-rate"+suffix,e));
    }
    private static void execute(Map<String,String> o,Path stage,List<String> warnings,Map<String,Object> manifest)throws Exception {
        Path prefix=Path.of(FollowupSupport.required(o,"bfile")).toAbsolutePath();
        for(String ext:new String[]{".bed",".bim",".fam"}) {
            Path file=Path.of(prefix+ext);
            if(!Files.isRegularFile(file))throw new NoSuchFileException(file.toString());
            manifest.put(ext.substring(1)+"_sha256",FollowupSupport.hash(file));
        }
        var ids=IbisBed.samples(Path.of(prefix+".fam"),FollowupSupport.bool(o,"family-ids",false));
        if(ids.size()>32)warnings.add("IBIS 1.20.9 can misread sample slots 33–64 in each 64-person block in the qualified Linux build. Java uses the BED genotypes directly. Verify with original IBIS on unions of at most 32 people; see docs/literature/ibis/NATIVE.md.");
        boolean two=FollowupSupport.bool(o,"ibd2",false),hbd=FollowupSupport.bool(o,"hbd",false);
        var settings=new IbisDetector.Options(threshold(o,"",436,7,.004f),
                two?threshold(o,"2",186,2,.008f):null,hbd?threshold(o,"-hbd",186,3,.008f):null);
        float gap=(float)FollowupSupport.number(o,"max-gap-cm",100000);
        if(!Float.isFinite(gap)||gap<=0)throw new IOException("Choose a finite positive --max-gap-cm");
        String header="chromosome\tstart_bp\tend_bp\ttype\tstart_cm\tend_cm\tlength_cm\tmarkers\terrors\terror_density\n";
        var fmt=new DecimalFormat("0.000000",DecimalFormatSymbols.getInstance(Locale.ROOT));
        long[] segments=new long[3];IbisBed.Counts counts;
        try(var pair=Files.newBufferedWriter(stage.resolve("segments.tsv"));
            var single=hbd?Files.newBufferedWriter(stage.resolve("hbd.tsv")):null) {
            pair.write("iid1\tiid2\t"+header);if(single!=null)single.write("iid\t"+header);
            counts=IbisBed.scan(prefix,ids.size(),o.get("chromosome"),FollowupSupport.bool(o,"no-convert",false),gap,settings,c->{
                boolean same=c.person2()<0;
                BufferedWriter writer=same?single:pair;
                writer.write(ids.get(c.person1())+"\t");if(!same)writer.write(ids.get(c.person2())+"\t");
                writer.write(c.chromosome()+"\t"+c.firstBp()+"\t"+c.lastBp()+"\t"+c.type()+"\t"+
                        fmt.format(c.firstCm())+"\t"+fmt.format(c.lastCm())+"\t"+fmt.format(c.lengthCm())+"\t"+
                        c.markers()+"\t"+c.errors()+"\t"+fmt.format(c.density())+"\n");
                segments[same?2:c.type().equals("IBD2")?1:0]++;
            },warnings);
        }
        if(segments[0]+segments[1]==0)warnings.add("No between-person segments met the source window, marker, length and error criteria. Check map units and sample coverage.");
        manifest.put("samples",ids.size());manifest.put("markers",counts.markers());manifest.put("chromosomes",counts.chromosomes());
        manifest.put("ibd1_segments",segments[0]);manifest.put("ibd2_segments",segments[1]);manifest.put("hbd_segments",segments[2]);
    }
}

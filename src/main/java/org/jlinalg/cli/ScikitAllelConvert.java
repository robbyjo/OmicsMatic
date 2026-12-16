/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.vcf.*;
import eu.hoefel.nujan.hdf.HdfException;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** scikit-allel 1.2.1 projection of VCF labels, allele indices and posterior components. */
final class ScikitAllelConvert {
    private ScikitAllelConvert() {}
    static final String HELP="scikit-allel convert --vcf INPUT.vcf[.gz] --out NEW [--region CHR[:START-END]] "
            +"[--samples IDS.txt] [--fields GT,GP]. Writes genotypes.h5 with core variant labels and samples. "
            +"Default GT; GT width 2, GP width 3, ALT width 3. Use convert-original for other fields/cardinalities.";
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length<=1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println(HELP); return 0;
        }
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("vcf","out","samples","region","fields"));
            return VariantScoreAnalysis.execute("scikit-allel","convert",opts,out,err,
                    (dir,manifest,warnings)->convert(opts,dir,manifest,warnings));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See scikit-allel convert --help."); return 2;
        }
    }
    record Header(String[] names,List<Integer> selected) {}
    private static Header header(BufferedReader reader,Set<String> requested,Set<String> fields) throws IOException {
        var formats=new HashMap<String,VCFFormatHeaderLine>();
        String line;
        while ((line=reader.readLine())!=null && line.startsWith("##")) {
            if (line.startsWith("##FORMAT=")) {
                var def=new VCFFormatHeaderLine(line.substring("##FORMAT=".length()),VCFHeaderVersion.VCF4_2);
                if (formats.putIfAbsent(def.getID(),def)!=null) throw new IOException("Repeated FORMAT declaration "+def.getID());
            }
        }
        if (line==null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
            throw new IOException("Expected a VCF #CHROM header with FORMAT and sample columns");
        for (String f:fields) {
            var def=formats.get(f);
            if (def==null) throw new IOException("No VCF FORMAT declaration for requested "+f);
            if (f.equals("GP") && (def.getType()!=VCFHeaderLineType.Float || !(def.getCountType()==VCFHeaderLineCount.G
                    || (def.getCountType()==VCFHeaderLineCount.INTEGER && def.getCount()==3))))
                throw new IOException("Native conversion requires FORMAT/GP Type=Float and Number=3 or G; use convert-original for other declarations");
        }
        String[] cols=line.split("\t",-1);
        String[] names=Arrays.copyOfRange(cols,9,cols.length);
        return new Header(names,ScikitAllelSlice.select(names,requested));
    }

    private static boolean within(String line,ScikitAllelSlice.Region region) throws IOException {
        int tab=line.indexOf('\t'), next=line.indexOf('\t',tab+1);
        if (tab<1 || next<0) throw new IOException("Incomplete VCF CHROM/POS prefix");
        int bp=Integer.parseInt(line,tab+1,next,10);
        if (bp<1) throw new IOException("POS must be positive");
        return region.contains(line.substring(0,tab),bp);
    }

    private static final class Chunks {
        final int rows, samples, slots, sampleWidth;
        final List<byte[]> gt;
        final List<float[]> gp;
        final long[] truncated=new long[3]; // ALT records, GT calls, GP calls.
        Chunks(int rows,int samples,int sampleWidth,boolean withGT,boolean withGP) {
            this.rows=rows; this.samples=samples; this.sampleWidth=sampleWidth; slots=rows*sampleWidth;
            gt=withGT ? new ArrayList<>() : null;
            gp=withGP ? new ArrayList<>() : null;
            for (int s=0;s<samples;s+=sampleWidth) {
                if (gt!=null) gt.add(new byte[slots*2]);
                if (gp!=null) gp.add(new float[slots*3]);
            }
        }
        void reset() {
            if (gt!=null) for (byte[] chunk:gt) Arrays.fill(chunk,(byte)-1);
            if (gp!=null) for (float[] chunk:gp) Arrays.fill(chunk,Float.NaN);
        }
        void read(int row,String[] cols,List<Integer> selected,int nAlt) throws IOException {
            List<String> format=Arrays.asList(cols[8].split(":",-1));
            if (new HashSet<>(format).size()!=format.size()) throw new IOException("Repeated FORMAT key at "+cols[0]+":"+cols[1]);
            int gtField=format.indexOf("GT"),gpField=format.indexOf("GP");
            for (int s=0;s<samples;s++) {
                String[] data=cols[9+selected.get(s)].split(":",-1);
                int chunk=s/sampleWidth, cell=(row%rows)*sampleWidth+s%sampleWidth;
                if (gt!=null && gtField>=0 && gtField<data.length) {
                    String[] alleles=data[gtField].split("[|/]",-1);
                    if (alleles.length>2) truncated[1]++;
                    for (int a=0;a<Math.min(2,alleles.length);a++) {
                        if (alleles[a].equals(".") || alleles[a].isEmpty()) continue;
                        int index=Integer.parseInt(alleles[a]);
                        if (index<0 || index>127 || index>nAlt) throw new IOException("Invalid int8 GT allele "+index+" at "+cols[0]+":"+cols[1]);
                        gt.get(chunk)[2*cell+a]=(byte)index;
                    }
                }
                if (gp!=null && gpField>=0 && gpField<data.length) {
                    String[] values=data[gpField].split(",",-1);
                    if (values.length>3) truncated[2]++;
                    for (int k=0;k<Math.min(3,values.length);k++) {
                        if (values[k].equals(".") || values[k].isEmpty()) continue;
                        gp.get(chunk)[3*cell+k]=Float.parseFloat(values[k]);
                    }
                }
            }
        }
        void flush(int origin,int n,ScikitAllelWriter writer) throws HdfException {
            writer.metadata(origin,n);
            for (int s=0;s<samples;s+=sampleWidth) {
                int[] offset={origin,s,0};
                if (writer.gt!=null) writer.gt.writeData(offset,gt.get(s/sampleWidth),true);
                if (writer.gp!=null) writer.gp.writeData(offset,gp.get(s/sampleWidth),true);
            }
        }
    }

    private static void convert(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path path=ScikitAllelSlice.requiredFile(opts,"vcf");
        var names=ScikitAllelSlice.requestedSamples(opts);
        var region=ScikitAllelSlice.Region.parse(opts.get("region"));
        var list=Arrays.asList(opts.getOrDefault("fields","GT").split(",",-1));
        var fields=new LinkedHashSet<>(list);
        if (list.size()!=fields.size() || !Set.of("GT","GP").containsAll(fields))
            throw new IOException("--fields accepts GT and GP, each listed once");
        var widths=new ScikitAllelWriter.Widths();
        Header head;
        int rows=0;
        try (var reader=FollowupSupport.textReader(path)) {
            head=header(reader,names,fields);
            for (String line;(line=reader.readLine())!=null;) if (within(line,region)) {
                widths.see(line); rows=Math.incrementExact(rows);
            }
        }
        manifest.put("selected_variants",rows);
        int ns=head.selected.size();
        manifest.put("selected_samples",ns);
        manifest.put("region",opts.getOrDefault("region","all"));
        manifest.put("call_fields",fields);
        if (rows==0) {
            warnings.add("No variant starts in the requested VCF region. Like scikit-allel 1.2.1, no HDF5 callset was created.");
            return;
        }
        int rowWidth=Math.min(ns,64);
        int chunkRows=ScikitAllelWriter.chunkRows(rows,ns,widths);
        var chunks=new Chunks(chunkRows,ns,rowWidth,fields.contains("GT"),fields.contains("GP"));
        String[] samples=head.selected.stream().map(i->head.names[i]).toArray(String[]::new);
        try (var h=new ScikitAllelWriter(dir.resolve("genotypes.h5"),rows,samples,widths,chunkRows,rowWidth,fields);
             var reader=FollowupSupport.textReader(path)) {
            var next=header(reader,names,fields);
            if (!Arrays.equals(head.names,next.names)) throw new IOException("VCF sample header changed between passes");
            int r=0;
            for (String line;(line=reader.readLine())!=null;) {
                if (!within(line,region)) continue;
                if (r>=rows) throw new IOException("VCF record count changed between passes");
                String[] col=line.split("\t",-1);
                if (col.length!=9+head.names.length) throw new IOException("Incorrect number of VCF sample columns at selected record "+(r+1));
                if (r%chunkRows==0) chunks.reset();
                String[] alternatives=col[4].equals(".") ? new String[0] : col[4].split(",",-1);
                if (alternatives.length>3) chunks.truncated[0]++;
                h.marker(r,col,alternatives);
                chunks.read(r,col,head.selected,alternatives.length);
                r++;
                if (r%chunkRows==0 || r==rows) {
                    int origin=((r-1)/chunkRows)*chunkRows;
                    chunks.flush(origin,r-origin,h);
                }
            }
            if (r!=rows) throw new IOException("VCF record count changed between passes");
        } catch (HdfException ex) {
            throw new IOException("HDF5 projection could not be written: "+ex.getMessage(),ex);
        }
        manifest.put("ascii_widths",Map.of("CHROM",widths.chrom,"ID",widths.id,"REF",widths.ref,"ALT",widths.alt));
        manifest.put("chunk_rows",chunkRows);
        manifest.put("chunk_samples",rowWidth);
        manifest.put("records_with_ALT_beyond_width",chunks.truncated[0]);
        manifest.put("genotypes_beyond_width",chunks.truncated[1]);
        manifest.put("posteriors_beyond_width",chunks.truncated[2]);
        if (Arrays.stream(chunks.truncated).anyMatch(x->x>0))
            warnings.add("Source-width truncation: "+chunks.truncated[0]+" ALT records exceeded three alleles, "
                    +chunks.truncated[1]+" GT calls exceeded two slots, and "+chunks.truncated[2]
                    +" GP calls exceeded three entries. Choose appropriate widths in the original scikit-allel API if the full vectors are needed.");
    }
}

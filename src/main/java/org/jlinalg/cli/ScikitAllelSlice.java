/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import io.jhdf.object.datatype.FixedPoint;
import io.jhdf.object.datatype.FloatingPoint;
import io.jhdf.object.datatype.StringData;
import io.jhdf.object.datatype.VariableLength;
import java.io.IOException;
import java.io.PrintStream;
import java.lang.reflect.Array;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** Read bounded genotype and posterior hyperslabs from a scikit-allel VCF callset. */
final class ScikitAllelSlice {
    private ScikitAllelSlice() {}
    static final String HELP = "scikit-allel slice --input CALLSET.h5 --out NEW [--region CHR[:START-END]] "
            + "[--samples IDS.txt] [--fields GT,GP] [--group HDF5_GROUP] [--chromosome-if-absent CHR]. "
            + "Default field GT. Coordinates are 1-based inclusive. Preserves HDF5 sample and variant order.";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length <= 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","out","region","samples","fields","group","chromosome-if-absent"));
            return VariantScoreAnalysis.execute("scikit-allel","slice",options,out,err,
                    (dir,manifest,warnings) -> slice(options,dir,manifest,warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See scikit-allel slice --help.");
            return 2;
        }
    }

    record Region(String chromosome,long start,long end) {
        private static final Pattern REGION = Pattern.compile("([^:\\s]+)(?::([0-9]+)-([0-9]+))?");
        static Region parse(String value) throws IOException {
            if (value == null) return new Region(null,1,Long.MAX_VALUE);
            var match = REGION.matcher(value);
            if (!match.matches()) throw new IOException("Expected --region CHR or CHR:START-END");
            long start = match.group(2) == null ? 1 : Long.parseLong(match.group(2));
            long end = match.group(3) == null ? Long.MAX_VALUE : Long.parseLong(match.group(3));
            if (start < 1 || end < start) throw new IOException("Region coordinates must satisfy 1 <= START <= END");
            return new Region(match.group(1),start,end);
        }
        boolean contains(String chrom,long position) {
            return (chromosome == null || chromosome.equals(chrom)) && position >= start && position <= end;
        }
    }

    record Run(int start,int count) {}
    record CallField(String name,Dataset dataset,int width) {
        Object read(int row,int rows,Run samples) {
            if (dataset.getDimensions().length == 2)
                return dataset.getDataFlat(new long[]{row,samples.start},new int[]{rows,samples.count});
            return dataset.getDataFlat(new long[]{row,samples.start,0},new int[]{rows,samples.count,width});
        }
        String vector(Object slab,int cell) throws IOException {
            var text = new StringBuilder();
            for (int k=0;k<width;k++) {
                if (k>0) text.append(',');
                int i=cell*width+k;
                if (name.equals("GT")) {
                    long allele=Array.getLong(slab,i);
                    if (allele < -1) throw new IOException("GT contains an allele below the supported missing value -1");
                    text.append(allele);
                } else if (slab instanceof float[] floats) text.append(floats[i]);
                else text.append(Array.getDouble(slab,i));
            }
            return text.toString();
        }
    }

    static Path requiredFile(Map<String,String> opts,String key) throws IOException {
        Path file=Path.of(FollowupSupport.required(opts,key));
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+file);
        return file;
    }

    static Set<String> requestedSamples(Map<String,String> opts) throws IOException {
        if (!opts.containsKey("samples")) return null;
        var result=new LinkedHashSet<String>();
        try (var reader=FollowupSupport.textReader(requiredFile(opts,"samples"))) {
            for (String name; (name=reader.readLine())!=null;) {
                if (name.isBlank() || !result.add(name)) throw new IOException("Blank or repeated requested sample: "+name);
            }
        }
        if (result.isEmpty()) throw new IOException("The requested sample list is empty");
        return result;
    }

    static List<Integer> select(String[] names,Set<String> requested) throws IOException {
        var seen=new HashSet<String>();
        var selected=new ArrayList<Integer>();
        for (int s=0;s<names.length;s++) {
            if (names[s].isBlank() || !seen.add(names[s])) throw new IOException("Blank or duplicate sample ID in callset: "+names[s]);
            if (requested==null || requested.contains(names[s])) selected.add(s);
        }
        if (requested!=null && selected.size()!=requested.size()) {
            var missing=new LinkedHashSet<>(requested);
            missing.removeAll(seen);
            throw new IOException("Unknown requested samples: "+String.join(", ",missing));
        }
        return selected;
    }

    private static List<Run> runs(List<Integer> indices) {
        var result=new ArrayList<Run>();
        int i=0;
        while (i<indices.size()) {
            int start=indices.get(i), n=1;
            while (i+n<indices.size() && indices.get(i+n)==start+n) n++;
            result.add(new Run(start,n));
            i+=n;
        }
        return result;
    }

    private static Group group(Group parent,String name) throws IOException {
        if (parent.getChildren().get(name) instanceof Group g) return g;
        throw new IOException("Missing HDF5 group "+parent.getPath()+"/"+name);
    }
    private static Dataset dataset(Group parent,String name) throws IOException {
        if (parent.getChildren().get(name) instanceof Dataset d) return d;
        throw new IOException("Missing required HDF5 dataset "+parent.getPath()+"/"+name+"; restore it or request a stored field");
    }
    private static int[] dims(Dataset data) throws IOException {
        for (long n:data.getDimensionsAsLong()) if (n<0 || n>Integer.MAX_VALUE)
            throw new IOException("HDF5 axis exceeds the Java reader's addressable range: "+data.getPath());
        return data.getDimensions();
    }
    private static void requireTextVector(Dataset d,int length) throws IOException {
        boolean text=d.getDataType() instanceof StringData || d.getDataType() instanceof VariableLength v && v.isVariableLengthString();
        if (!Arrays.equals(dims(d),new int[]{length}) || !text)
            throw new IOException(d.getPath()+" must be a length-"+length+" vector of HDF5 strings");
    }
    private static void checkIntegers(Dataset d,boolean signed) throws IOException {
        if (!(d.getDataType() instanceof FixedPoint type) || (signed && !type.isSigned())
                || (!type.isSigned() && type.getSize()==8) || !Set.of(1,2,4,8).contains(type.getSize()))
            throw new IOException(d.getPath()+" must contain "+(signed?"signed ":"")+"integer values representable as a Java long");
    }

    private static void slice(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path path=requiredFile(opts,"input");
        Region region=Region.parse(opts.get("region"));
        String declared=opts.get("chromosome-if-absent");
        if (declared!=null && (!Region.REGION.matcher(declared).matches() || declared.contains(":")))
            throw new IOException("--chromosome-if-absent must be one chromosome name");
        Set<String> requested=requestedSamples(opts);
        List<String> fieldNames=Arrays.asList(opts.getOrDefault("fields","GT").split(",",-1));
        if (!Set.of("GT","GP").containsAll(fieldNames) || new HashSet<>(fieldNames).size()!=fieldNames.size())
            throw new IOException("--fields must contain GT, GP or both, with each name listed once");
        try (var hdf=new HdfFile(path)) {
            Group root=hdf;
            for (String part:opts.getOrDefault("group","/").split("/")) if (!part.isEmpty()) root=group(root,part);
            var variants=group(root,"variants");
            var calls=group(root,"calldata");
            var pos=dataset(variants,"POS");
            var sampleData=dataset(root,"samples");
            if (dims(pos).length!=1 || dims(sampleData).length!=1) throw new IOException("POS and samples must be one-dimensional");
            checkIntegers(pos,false);
            int n=pos.getDimensions()[0], ns=sampleData.getDimensions()[0];
            requireTextVector(sampleData,ns);
            String[] names=ns==0 ? new String[0] : (String[])sampleData.getDataFlat();
            List<Integer> selected=select(names,requested);
            Dataset chrom=variants.getChildren().containsKey("CHROM") ? dataset(variants,"CHROM") : null;
            if (chrom!=null) {
                requireTextVector(chrom,n);
                if (declared!=null) throw new IOException("--chromosome-if-absent applies only when variants/CHROM is absent");
            } else if (declared==null) throw new IOException("Missing variants/CHROM; for a verified single-contig callset supply --chromosome-if-absent CHR");
            else warnings.add("Chromosome identity was supplied with --chromosome-if-absent. Confirm the source is a single-contig callset.");
            var fields=new ArrayList<CallField>();
            var descriptors=new LinkedHashMap<String,Object>();
            for (String name:fieldNames) {
                var data=dataset(calls,name);
                int[] d=dims(data);
                if (d.length<2 || d.length>3 || d[0]!=n || d[1]!=ns || (d.length==3 && d[2]<1))
                    throw new IOException(data.getPath()+" must have matching variant and sample axes and a nonempty component axis if present");
                if (name.equals("GT")) checkIntegers(data,true);
                else if (!(data.getDataType() instanceof FloatingPoint))
                    throw new IOException("calldata/GP must have floating-point dtype");
                fields.add(new CallField(name,data,d.length==3 ? d[2] : 1));
                descriptors.put(name,Map.of("shape",d,"storage_bytes_per_value",data.getDataType().getSize(),
                        "value_type",name.equals("GT") ? "signed integer" : "floating point"));
            }
            manifest.put("stored_fields",descriptors);
            manifest.put("source_variants",n);
            manifest.put("source_samples",ns);
            manifest.put("selected_samples",selected.size());
            manifest.put("group",root.getPath());
            manifest.put("region",opts.getOrDefault("region","all"));
            manifest.put("chromosome_source",chrom==null?"user declaration":"variants/CHROM");
            try (var sampleOut=VariantScoreAnalysis.output(dir,"samples.tsv","sample_index","sample")) {
                for (int s:selected) sampleOut.printRecord(s,names[s]);
            }
            var header=new ArrayList<>(List.of("variant_index","chromosome","position","sample_index","sample"));
            header.addAll(fieldNames);
            long kept=0;
            long valuesPerSite=fields.stream().mapToLong(CallField::width).sum()*selected.size();
            int batch=(int)Math.max(1,Math.min(1024,1048576L/Math.max(1,valuesPerSite)));
            List<Run> sampleRuns=runs(selected);
            try (var variantOut=VariantScoreAnalysis.output(dir,"variants.tsv","variant_index","chromosome","position");
                 var callOut=VariantScoreAnalysis.output(dir,"calls.tsv",header.toArray(String[]::new))) {
                for (int i=0;i<n;) {
                    int count=Math.min(8192,n-i);
                    Object positions=pos.getDataFlat(new long[]{i},new int[]{count});
                    String[] chroms=chrom==null ? null : new String[count];
                    var candidates=new ArrayList<Integer>();
                    for (int j=0;j<count;j++) {
                        long bp=Array.getLong(positions,j);
                        if (bp<1) throw new IOException("Invalid positive POS at variant index "+(i+j));
                        if (bp>=region.start() && bp<=region.end()) candidates.add(j);
                    }
                    if (chrom!=null) for (Run span:runs(candidates)) {
                        String[] labels=(String[])chrom.getDataFlat(new long[]{i+span.start},new int[]{span.count});
                        System.arraycopy(labels,0,chroms,span.start,span.count);
                    }
                    var retained=new ArrayList<Integer>();
                    for (int j:candidates) {
                        String label=chroms==null ? declared : chroms[j];
                        long bp=Array.getLong(positions,j);
                        if (label.isBlank()) throw new IOException("Blank chromosome at variant index "+(i+j));
                        if (region.contains(label,bp)) {
                            retained.add(j);
                            variantOut.printRecord(i+j,label,bp);
                        }
                    }
                    kept+=retained.size();
                    for (Run run:runs(retained)) {
                        for (int j=0;j<run.count;) {
                            int block=Math.min(batch,run.count-j);
                            writeBlock(i,run.start+j,block,positions,chroms,declared,names,sampleRuns,fields,callOut);
                            j+=block;
                        }
                    }
                    i+=count;
                }
            }
            manifest.put("selected_variants",kept);
            manifest.put("call_rows",kept*selected.size());
            if (kept==0 || selected.isEmpty()) warnings.add("Selection contains no calls. Check the exact chromosome label, inclusive coordinates and sample axis.");
        }
    }

    private static void writeBlock(int first,int offset,int rows,Object positions,String[] chroms,String declared,
                                   String[] names,List<Run> sampleRuns,List<CallField> fields,
                                   VariantScoreAnalysis.TableWriter out) throws IOException {
        Object[][] slabs=new Object[sampleRuns.size()][fields.size()];
        for (int s=0;s<sampleRuns.size();s++)
            for (int f=0;f<fields.size();f++) slabs[s][f]=fields.get(f).read(first+offset,rows,sampleRuns.get(s));
        Object[] values=new Object[5+fields.size()];
        for (int r=0;r<rows;r++) {
            values[0]=first+offset+r;
            values[1]=chroms==null ? declared : chroms[offset+r];
            values[2]=Array.getLong(positions,offset+r);
            for (int k=0;k<sampleRuns.size();k++) {
                var run=sampleRuns.get(k);
                for (int s=0;s<run.count;s++) {
                    values[3]=run.start+s;
                    values[4]=names[run.start+s];
                    for (int f=0;f<fields.size();f++)
                        values[5+f]=fields.get(f).vector(slabs[k][f],r*run.count+s);
                    out.printRecord(values);
                }
            }
        }
    }
}

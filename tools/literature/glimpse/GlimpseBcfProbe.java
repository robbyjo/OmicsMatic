/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole original BCF diagnostic witnesses; not an imputation algorithm. */
public final class GlimpseBcfProbe {
    private GlimpseBcfProbe() { }
    private static MessageDigest digest()throws Exception { return MessageDigest.getInstance("SHA-256"); }
    private static void frame(MessageDigest hash,String value) {
        byte[] raw=value.getBytes(StandardCharsets.UTF_8);
        hash.update(java.nio.ByteBuffer.allocate(4).putInt(raw.length).array());hash.update(raw);
    }
    public static void main(String[] args)throws Exception {
        if(args.length==4&&args[0].equals("--chunks")) {
            Path input=Path.of(args[2]);
            var plan=GlimpseChunks.read(input,args[1],new GlimpseChunks.Limits(16000000,100000,10000));
            var chunks=new ArrayList<Object>();
            for(var chunk:plan.chunks())chunks.add(Map.of("index",chunk.index(),"input",chunk.input().literal(),
                    "output",chunk.output().literal(),"original_metrics",chunk.originalMetrics(),"variant_rows",chunk.variantRows()));
            writeJson(Path.of(args[3]),Map.of("status","READ_COMPLETE_ORIGINAL_GLIMPSE_CHUNK_MANIFEST",
                    "edition",args[1],"file",pin(input,16000000,()->{}),"chunks",chunks,
                    "reported_variant_rows",plan.reportedVariantRows(),"imputation_adapter_qualified",false,"catalog_credit",0));
            return;
        }
        if(args.length!=2)throw new IllegalArgumentException("Require complete original BCF and NEW diagnostic JSON");
        Path source=Path.of(args[0]),output=Path.of(args[1]);
        var data=digest();var markers=digest();var fieldHashes=new TreeMap<String,MessageDigest>();
        var sampleNames=new ArrayList<String>();long[] calls={0},phased={0},missing={0},nonfinite={0};
        String[] first={null},last={null};
        var limits=new ShapeitBcf.Limits(100000,10000000,100000000,8589934592L,68719476736L,
                1073741824,100000,33554432,16777216,32767,255,64,100000000);
        var report=ShapeitBcf.read(source,limits,new ShapeitBcf.Visitor() {
            @Override public void header(ShapeitBcf.HeaderView header) {
                sampleNames.addAll(header.samples());
            }
            @Override public void row(ShapeitBcf.Row row)throws java.io.IOException {
                String locus=row.contig()+":"+row.position();if(first[0]==null)first[0]=locus;last[0]=locus;
                frame(data,row.rawWireSha256());
                for(String s:List.of(row.contig(),Integer.toString(row.position()),row.reference(),String.join(",",row.alternates())))frame(markers,s);
                for(var field:row.formats()) {
                    var hash=fieldHashes.computeIfAbsent(field.name(),key->{try{return digest();}catch(Exception impossible){throw new AssertionError(impossible);}});
                    frame(hash,field.type()+":"+field.width()+":"+field.cells());hash.update(field.payload());
                    if(field.type()==5)for(int bits:field.floatBits())
                        if(bits!=0x7f800001&&bits!=0x7f800002&&!Float.isFinite(Float.intBitsToFloat(bits)))nonfinite[0]++;
                }
                var gt=row.format("GT");
                if(gt!=null)for(int s=0;s<gt.cells();s++) {
                    calls[0]++;int[] encoded=gt.cellIntegers(s);boolean phase=encoded.length>1,absent=encoded.length==0;
                    for(int i=0;i<encoded.length;i++) {
                        if(encoded[i]==0||encoded[i]==ShapeitBcf.MISSING)absent=true;
                        if(i>0&&(encoded[i]&1)==0)phase=false;
                    }
                    if(absent)missing[0]++;else if(phase)phased[0]++;
                }
            }
        },()->{});
        if(!report.complete())throw new java.io.IOException("Complete original BCF EOF was not reached");
        var hashes=new TreeMap<String,String>();fieldHashes.forEach((name,hash)->hashes.put(name,HexFormat.of().formatHex(hash.digest())));
        var result=new LinkedHashMap<String,Object>();result.put("status","READ_COMPLETE_ORIGINAL_BCF_DIAGNOSTIC_ONLY");
        result.put("file",pin(source,8589934592L,()->{}));result.put("samples",sampleNames);result.put("records",report.records());
        result.put("genotype_cells",report.genotypeCells());result.put("observed_GT_cells",calls[0]);result.put("phased_GT_cells",phased[0]);
        result.put("missing_GT_cells",missing[0]);result.put("nonfinite_nonmissing_float_values_retained",nonfinite[0]);
        result.put("first_locus",first[0]);result.put("last_locus",last[0]);
        result.put("ordered_complete_record_wire_sha256",HexFormat.of().formatHex(data.digest()));
        result.put("ordered_marker_sha256",HexFormat.of().formatHex(markers.digest()));result.put("complete_FORMAT_wire_sha256",hashes);
        result.put("biological_accuracy_proven",false);result.put("omicsmatic_imputation_adapter_qualified",false);result.put("catalog_credit",0);
        writeJson(output,result);
    }
}

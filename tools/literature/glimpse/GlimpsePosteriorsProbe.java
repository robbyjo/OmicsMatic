/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole-file driver; no fixture subset or imputation-family admission. */
public final class GlimpsePosteriorsProbe {
    private GlimpsePosteriorsProbe() { }
    private static final ShapeitBcf.Limits RAW=new ShapeitBcf.Limits(100000,10000000,1000000000,8589934592L,68719476736L,
            1073741824,100000,33554432,16777216,32767,255,64,100000000);
    private static final GlimpseCsi.Limits INDEX=new GlimpseCsi.Limits(8589934592L,68719476736L,1073741824,100000,1000000,4000000,10000000,33554432,67108864);
    private static void equal(ShapeitBcf.Field a,ShapeitBcf.Field b)throws IOException {
        if(!a.name().equals(b.name())||a.type()!=b.type()||a.width()!=b.width()||a.cells()!=b.cells()||!Arrays.equals(a.payload(),b.payload()))
            throw new IOException("Whole paired BCF typed field differs: "+a.name());
    }
    private static void equal(ShapeitBcf.Row a,ShapeitBcf.Row b)throws IOException {
        if(!a.contig().equals(b.contig())||a.position()!=b.position()||a.referenceLength()!=b.referenceLength()
                ||!a.id().equals(b.id())||!a.reference().equals(b.reference())||!a.alternates().equals(b.alternates())
                ||a.qualityBits()!=b.qualityBits()||!a.filters().equals(b.filters())||!a.info().keySet().equals(b.info().keySet())||a.formats().size()!=b.formats().size())
            throw new IOException("Whole paired BCF record/INFO identity differs at "+a.ordinal());
        for(String name:a.info().keySet())equal(a.info().get(name),b.info().get(name));
        for(var field:a.formats()) { var other=b.format(field.name());if(other==null)throw new IOException("Whole BCF FORMAT field absent");equal(field,other); }
    }
    public static void main(String[] args)throws Exception {
        if(args.length==4&&args[0].equals("--index")) {
            Path bcf=Path.of(args[1]),csi=Path.of(args[2]);GlimpseCsiWriter.build(bcf,csi,RAW,INDEX,()->{});long rows=0;
            try(var stream=new GlimpseBcfStream(bcf,csi,RAW,INDEX,()->{})) { stream.header();while(stream.next()!=null)rows++;stream.finish(); }
            writeJson(Path.of(args[3]),Map.of("status","PASS_COMPLETE_NATIVE_BCF_CSI_BUILD","records",rows,"bcf",pin(bcf,INDEX.fileBytes(),()->{}),"csi",pin(csi,INDEX.fileBytes(),()->{}),"catalog_credit",0));return;
        }
        if(args.length==8&&args[0].equals("--associate")) {
            var report=GlimpsePosteriors.associate(Path.of(args[1]),Path.of(args[2]),Path.of(args[3]),Path.of(args[4]),Path.of(args[5]),Path.of(args[6]),RAW,INDEX,()->{});
            var result=new LinkedHashMap<String,Object>();result.put("status","PASS_COMPLETE_GLIMPSE1_GT_GP_ASSOCIATION_COMPONENT");
            result.put("records",report.records());result.put("samples",report.samples());result.put("complete",report.complete());
            result.put("missing_GP_cells",report.missingGpCells());result.put("nonfinite_nonmissing_GP_values_retained",report.nonfiniteGpValues());
            result.put("outside_unit_GP_values_retained",report.outsideUnitGpValues());
            result.put("phased",report.phased());result.put("phased_csi",report.phasedCsi());result.put("ligated",report.ligated());result.put("ligated_csi",report.ligatedCsi());
            result.put("output",report.output());result.put("output_csi",report.outputCsi());
            result.put("warnings",List.of("Original GT and GP payload bits are retained without normalization or repair. Missing/nonfinite/out-of-domain probabilities require review before downstream scientific use.",
                    "This component does not qualify a complete imputation adapter, reproduce author data or establish biological accuracy."));
            result.put("imputation_adapter_qualified",false);result.put("catalog_credit",0);writeJson(Path.of(args[7]),result);
            System.out.println("PASS_COMPLETE_GLIMPSE1_GT_GP_ASSOCIATION_COMPONENT records="+report.records());return;
        }
        if(args.length==6&&args[0].equals("--compare")) {
            long rows=0;int samples;
            try(var first=new GlimpseBcfStream(Path.of(args[1]),Path.of(args[2]),RAW,INDEX,()->{});
                var second=new GlimpseBcfStream(Path.of(args[3]),Path.of(args[4]),RAW,INDEX,()->{})) {
                var a=first.header();var b=second.header();samples=a.samples().size();
                if(!a.samples().equals(b.samples())||!new HashSet<>(a.contigs().values()).equals(new HashSet<>(b.contigs().values())))throw new IOException("Whole BCF sample/declared contig populations differ");
                while(true) {
                    var x=first.next();var y=second.next();
                    if(x==null||y==null) { if(x!=null||y!=null)throw new IOException("Whole paired BCF populations differ");break; }
                    equal(x,y);rows++;
                }
                first.finish();second.finish();
            }
            writeJson(Path.of(args[5]),Map.of("status","PASS_WHOLE_ORDERED_BCF_TYPED_PAYLOAD_COMPARISON","records",rows,"samples",samples,
                    "all_INFO_and_FORMAT_payload_bits_compared",true,"all_declared_contigs_compared",true,"imputation_adapter_qualified",false,"catalog_credit",0));
            System.out.println("PASS_WHOLE_ORDERED_BCF_TYPED_PAYLOAD_COMPARISON records="+rows);return;
        }
        if(args.length==9&&args[0].equals("--partition")) {
            long[] count={0,0};int window=Integer.parseInt(args[7]);if(window<1)throw new IllegalArgumentException("Positive genomic window required");
            try(var all=new GlimpseBcfStream(Path.of(args[1]),Path.of(args[2]),RAW,INDEX,()->{});
                var even=new GlimpseBcfStream(Path.of(args[3]),Path.of(args[4]),RAW,INDEX,()->{});
                var odd=new GlimpseBcfStream(Path.of(args[5]),Path.of(args[6]),RAW,INDEX,()->{})) {
                var header=all.header();
                if(!header.samples().equals(even.header().samples())||!header.samples().equals(odd.header().samples()))throw new IOException("Partition sample order differs");
                for(ShapeitBcf.Row row;(row=all.next())!=null;) {
                    if(row.referenceLength()!=1||row.reference().length()!=1||row.alternates().stream().anyMatch(a->a.length()!=1))
                        throw new IOException("Whole original SNP baseline partition check does not silently change span-overlap semantics");
                    int part=((row.position()-1)/window)%2;var copy=(part==0?even:odd).next();
                    if(copy==null)throw new IOException("Native CSI partition omitted original records");equal(row,copy);count[part]++;
                }
                if(even.next()!=null||odd.next()!=null)throw new IOException("Native CSI partition has extra or duplicate records");all.finish();even.finish();odd.finish();
            }
            writeJson(Path.of(args[8]),Map.of("status","PASS_COMPLETE_ORIGINAL_SNP_INDEX_PARTITION","records",count[0]+count[1],"even_records",count[0],"odd_records",count[1],
                    "window_bp",window,"all_INFO_and_FORMAT_payload_bits_compared",true,"no_original_variant_subset",true,"catalog_credit",0));return;
        }
        throw new IllegalArgumentException("Require --associate phased CSI ligated CSI NEW-BCF NEW-CSI NEW-JSON or --compare BCF CSI BCF CSI NEW-JSON");
    }
}

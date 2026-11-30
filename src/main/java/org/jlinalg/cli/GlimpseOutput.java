/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Scientific output admission against an independently completed whole expected marker ledger. */
final class GlimpseOutput {
    private GlimpseOutput() { }
    record Report(long records,long genotypeCells,long phasedDiploidCells,boolean originalIndex,boolean complete) { }
    static Report inspect(Path bcf,GlimpseRequest.Task task,GlimpseMarkers.Store expected,GlimpseChunks.Region interval,
                          boolean requirePhase,boolean requireGp,GlimpseRequest.Limits limits,Runnable check)throws IOException {
        Path csi=Path.of(bcf+".csi");boolean originalIndex=Files.exists(csi,LinkOption.NOFOLLOW_LINKS);
        if(!Files.isRegularFile(bcf,LinkOption.NOFOLLOW_LINKS)||Files.size(bcf)==0)throw new IOException("Original GLIMPSE returned no complete BCF output; a zero process exit is not success");
        if(!originalIndex)GlimpseCsiWriter.build(bcf,csi,GlimpseVariants.rawLimits(limits),GlimpseVariants.indexLimits(limits),check);
        long rows=0,cells=0,phased=0;
        try(var markers=expected.open(check);var source=new GlimpseBcfStream(bcf,csi,GlimpseVariants.rawLimits(limits),GlimpseVariants.indexLimits(limits),check)) {
            if(!source.header().samples().equals(task.target().samples().stream().map(GlimpseRequest.Sample::id).toList()))throw new IOException("Original GLIMPSE output cohort names/order differ; no sample repair");
            var marker=markers.next();while(marker!=null&&interval!=null&&marker.position()<interval.start())marker=markers.next();
            for(ShapeitBcf.Row row;(row=source.next())!=null;) {
                check.run();rows++;
                if(marker==null||interval!=null&&marker.position()>interval.end()||!row.contig().equals(task.contig())||row.position()!=marker.position()
                        ||!row.reference().equals(marker.reference())||!row.alternates().equals(List.of(marker.alternate())))
                    throw new IOException("Original GLIMPSE output omits, adds, reorders or changes declared source-eligible markers at row "+rows);
                var gt=row.format("GT");var gp=row.format("GP");
                if(gt==null||gt.cells()!=task.target().samples().size()||requireGp&&(gp==null||gp.type()!=5||gp.cells()!=gt.cells()))throw new IOException("Original GLIMPSE output requires the complete declared GT/GP cohort");
                var floating=new ArrayList<ShapeitBcf.Field>(row.info().values());floating.addAll(row.formats());
                for(var field:floating)if(field.type()==5)for(int bits:field.floatBits())
                    if(bits!=0x7f800001&&bits!=0x7f800002&&!Float.isFinite(Float.intBitsToFloat(bits)))
                        throw new IOException("Original GLIMPSE produced a nonfinite "+field.name()+" value; retain the original result and diagnose numerical failure");
                for(int s=0;s<gt.cells();s++) {
                    int ploidy=task.target().samples().get(s).ploidy();int[] calls=gt.cellIntegers(s);cells++;
                    if(cells>limits.genotypeCells()||calls.length!=ploidy)throw new IOException("Original output sample ploidy/cell capacity differs");
                    boolean phase=true;
                    for(int p=0;p<calls.length;p++) {
                        if(calls[p]==ShapeitBcf.MISSING||(calls[p]>>>1)==0)throw new IOException("Original imputation produced missing GT; no complete scientific result admitted");
                        if(p>0&&(calls[p]&1)==0)phase=false;
                    }
                    if(ploidy==2&&phase)phased++;if(requirePhase&&ploidy==2&&!phase)throw new IOException("Original final diploid GT is unphased; no phase is fabricated");
                    if(requireGp) {
                        int[] values=gp.cellFloatBits(s);if(values.length!=ploidy+1)throw new IOException("Original GP dimensions disagree with declared biallelic ploidy");
                        for(int bits:values) {
                            float value=Float.intBitsToFloat(bits);
                            if(bits==0x7f800001||!Float.isFinite(value)||value<0||value>1)
                                throw new IOException("Original imputation produced missing, nonfinite or out-of-domain GP; retain original values and diagnose numerical failure without normalization");
                        }
                    }
                }
                marker=markers.next();
            }
            source.finish();
            if(marker!=null&&(interval==null||marker.position()<=interval.end()))throw new IOException("Original GLIMPSE output ended before the complete declared marker population; no successful prefix");
            while(marker!=null)marker=markers.next();markers.finish();
        }
        if(rows==0)throw new IOException("Original stage has no admitted imputation records; no biological absence inferred");
        return new Report(rows,cells,phased,originalIndex,true);
    }
}

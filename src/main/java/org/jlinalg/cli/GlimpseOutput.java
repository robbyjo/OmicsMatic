/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Scientific output admission against an independently completed whole expected marker ledger. */
final class GlimpseOutput {
    private GlimpseOutput() { }
    private record Alleles(String reference,String alternate) { }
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
            int position=-1;var remaining=new HashMap<Alleles,Long>();
            for(ShapeitBcf.Row row;(row=source.next())!=null;) {
                check.run();rows++;
                if(row.position()!=position) {
                    if(!remaining.isEmpty())throw new IOException("Original GLIMPSE output omits declared allele occurrences at position "+position+" before row "+rows);
                    if(marker==null||interval!=null&&marker.position()>interval.end()||row.position()!=marker.position())
                        throw new IOException("Original GLIMPSE output omits, adds or reorders declared source-eligible coordinates at row "+rows+" (actual "+row.position()+", expected "+(marker==null?"EOF":marker.position())+")");
                    position=marker.position();long retained=0;
                    // HTSlib's synchronized reader groups and ranks same-position
                    // alleles across the target and reference. Its output need
                    // not retain the reference file's order within a coordinate.
                    // Check every exact occurrence without sorting or rewriting
                    // the original output, and retain strict coordinate order.
                    do {
                        var alleles=new Alleles(marker.reference(),marker.alternate());
                        if(!remaining.containsKey(alleles))retained+=256+4L*(alleles.reference().length()+alleles.alternate().length());
                        if(retained>limits.retainedBytes()/3||retained>Runtime.getRuntime().maxMemory()/6)
                            throw new IOException("Complete output allele-coordinate bucket exceeds retained capacity; no occurrence prefix admitted");
                        remaining.merge(alleles,1L,Math::addExact);marker=markers.next();
                    } while(marker!=null&&marker.position()==position);
                }
                if(!row.contig().equals(task.contig())||row.alternates().size()!=1)
                    throw new IOException("Original GLIMPSE output changes the declared contig or biallelic population at row "+rows);
                var alleles=new Alleles(row.reference(),row.alternates().get(0));Long occurrences=remaining.get(alleles);
                if(occurrences==null)throw new IOException("Original GLIMPSE output adds or changes declared source-eligible allele occurrences at row "+rows+" ("+row.contig()+":"+row.position()+":"+row.reference()+":"+row.alternates().get(0)+")");
                if(occurrences==1)remaining.remove(alleles);else remaining.put(alleles,occurrences-1);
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
            }
            source.finish();
            if(!remaining.isEmpty()||marker!=null&&(interval==null||marker.position()<=interval.end()))throw new IOException("Original GLIMPSE output ended before the complete declared marker population; no successful prefix");
            while(marker!=null)marker=markers.next();markers.finish();
        }
        if(rows==0)throw new IOException("Original stage has no admitted imputation records; no biological absence inferred");
        return new Report(rows,cells,phased,originalIndex,true);
    }
}

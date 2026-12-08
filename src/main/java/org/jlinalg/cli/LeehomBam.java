/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Objects;

/** leeHom's prealignment BAM path, preserving read order, auxiliary tags and duplicate originals. */
final class LeehomBam {
    private LeehomBam() {}

    static void process(Path input, Path dir, LeehomKernel kernel, LeehomProcess.Tally tally,
                        LeehomProcess.Selection cut, boolean keep, boolean allowAligned, boolean multiDriver) throws IOException {
        try (var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(input)) {
            var header=reader.getFileHeader().clone();
            if (allowAligned) header.setSortOrder(htsjdk.samtools.SAMFileHeader.SortOrder.unsorted);
            var pg=header.createProgramRecord();
            pg.setProgramName("OmicsMatic leeHom"); pg.setProgramVersion(kernel.revision());
            try (var writer=new LeehomBamWriter(header,dir.resolve("reads.bam"));
                 var selected=cut.enabled() ? new LeehomBamWriter(header,dir.resolve("eligible-merged.bam")) : null;
                 var reads=reader.iterator()) {
                while (reads.hasNext()) {
                    SAMRecord previous=reads.next();
                    checkRead(previous,allowAligned);
                    if (previous.getReadPairedFlag()) {
                        if (!reads.hasNext()) throw new IOException("No adjacent mate for "+previous.getReadName());
                        SAMRecord current=reads.next();
                        checkRead(current,allowAligned);
                        pair(previous,current,writer,selected,kernel,tally,cut,keep,multiDriver);
                    } else {
                        single(previous,writer,kernel,tally,keep);
                    }
                }
            }
        }
    }

    private static void checkRead(SAMRecord record,boolean allowAligned) throws IOException {
        LeehomBamWriter.capture(record);
        if (!allowAligned && (!record.getReadUnmappedFlag() || record.hasAttribute("NM") || record.hasAttribute("MD")))
            throw new IOException("BAM must contain prealignment reads without NM or MD; found "+record.getReadName());
        if (record.getReadLength()==0 || record.getReadString().equals("*"))
            throw new IOException("Missing sequence for "+record.getReadName());
    }

    private static String quality(SAMRecord r) {
        String q=r.getBaseQualityString();
        return q.equals("*") ? "0".repeat(r.getReadLength()) : q;
    }

    private static void pair(SAMRecord previous, SAMRecord current, LeehomBamWriter out, LeehomBamWriter selected,
                             LeehomKernel kernel, LeehomProcess.Tally tally, LeehomProcess.Selection cut,
                             boolean keep, boolean multiDriver) throws IOException {
        if (!current.getReadPairedFlag() || !current.getReadName().equals(previous.getReadName())
                || current.getFirstOfPairFlag()==current.getSecondOfPairFlag()
                || previous.getFirstOfPairFlag()==previous.getSecondOfPairFlag()
                || current.getFirstOfPairFlag()==previous.getFirstOfPairFlag())
            throw new IOException("BAM requires adjacent matching first and second mates: "+previous.getReadName());
        SAMRecord r1=previous.getFirstOfPairFlag() ? previous : current;
        SAMRecord r2=previous.getFirstOfPairFlag() ? current : previous;
        if (r2.getBaseQualityString().equals("*") && r1.getReadLength()!=r2.getReadLength())
            throw new IOException("The historical second-mate missing-quality fallback is undefined for unequal read lengths");
        var result=kernel.pair(r1.getReadString(),quality(r1),r2.getReadString(),quality(r2));
        int longer=Math.max(r1.getReadLength(),r2.getReadLength());
        tally.count(result,true,longer);
        if (result.code()!=' ' || result.sequence().isEmpty()) {
            if (result.code()!=' ') {
                markFailed(previous,result.code());
                markFailed(current,result.code());
            }
            out.addAlignment(previous); out.addAlignment(current);
            return;
        }
        // The original template is the second input record, independent of first/second mate flags.
        for (String key : List.of("RG","XI","YI","XJ","YJ")) {
            Object value=current.getAttribute(key);
            if (value!=null && !Objects.equals(value,previous.getAttribute(key)))
                throw new IOException("Merged mate tag "+key+" differs for "+current.getReadName());
        }
        // The source deletes the template's ZQ before querying it when the preceding record carries ZQ.
        if (previous.hasAttribute("ZQ")) throw new IOException("Historical leeHom cannot merge a pair whose first input record already has ZQ");
        SAMRecord merged=current.deepCopy();
        merged.setFlags(4);
        putSequence(merged,result);
        LeehomBamWriter.updateFlag(merged,current,result.sequence().length()>longer ? 2 : 3);
        if (merged.hasAttribute("ZQ")) {
            String zq=merged.getStringAttribute("ZQ");
            merged.setAttribute("ZQ",zq.isEmpty() ? null : sortedCodes(zq));
        }
        if (result.sequence().length()<5) markFailed(merged,'L');
        out.addAlignment(merged);
        if (selected!=null && tally.admit(result,cut)) selected.addAlignment(merged);
        if (keep) {
            // The multi driver takes its second duplicate after modifying the merge template.
            SAMRecord secondDuplicate=multiDriver ? merged : current;
            previous.setDuplicateReadFlag(true); secondDuplicate.setDuplicateReadFlag(true);
            out.addAlignment(previous); out.addAlignment(secondDuplicate);
        }
    }

    private static void single(SAMRecord r,LeehomBamWriter out,LeehomKernel kernel,
                               LeehomProcess.Tally tally,boolean keep) throws IOException {
        var result=kernel.single(r.getReadString(),quality(r));
        tally.count(result,false,r.getReadLength());
        SAMRecord duplicate=keep && !result.sequence().isEmpty() && r.getReadLength()!=result.sequence().length()
                ? r.deepCopy() : null;
        if (duplicate!=null && r.hasAttribute("FF")) LeehomBamWriter.remember(duplicate,LeehomBamWriter.capture(r));
        if (result.code()!=' ') markFailed(r,result.code());
        if (!result.sequence().isEmpty()) {
            if (duplicate!=null) {
                duplicate.setDuplicateReadFlag(true);
                out.addAlignment(duplicate);
            }
            r.setReadUnmappedFlag(true);
            putSequence(r,result);
            LeehomBamWriter.updateFlag(r,r,1);
        }
        out.addAlignment(r);
    }

    private static void putSequence(SAMRecord r,LeehomKernel.Result result) {
        r.setReadString(result.sequence()); r.setBaseQualityString(result.quality());
        r.setMappingQuality(0); r.setAlignmentStart(0); r.setMateAlignmentStart(0);
    }

    private static void markFailed(SAMRecord r,char code) {
        r.setReadFailsVendorQualityCheckFlag(true);
        String tags=Objects.toString(r.getAttribute("ZQ"),"")+code;
        r.setAttribute("ZQ",sortedCodes(tags));
    }

    private static String sortedCodes(String tags) {
        StringBuilder uniq=new StringBuilder();
        tags.chars().distinct().sorted().forEach(uniq::appendCodePoint);
        return uniq.toString();
    }
}

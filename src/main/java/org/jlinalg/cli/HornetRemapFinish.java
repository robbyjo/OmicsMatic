/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Combine both retained streams and emit a coordinate-sorted, indexed BAM. */
final class HornetRemapFinish {
    static final Set<String> OPTIONS=Set.of("keep","remap-keep","out");
    static final String HELP="""
            hornet-remap finish --keep EXTRACT.keep.bam --remap-keep FILTER/remap.keep.bam --out NEW
              Merge reads that needed no remapping with the original reads retained by the filter.
              Write unbiased.bam, a BAI index and merge-summary.tsv. Use streams from the same extraction.
            """;
    private HornetRemapFinish() {}
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path keep=HornetRemapFilter.input(opts,"keep"),remap=HornetRemapFilter.input(opts,"remap-keep");
        if (Files.isSameFile(keep,remap)) throw new IOException("Supply the two distinct retained streams to avoid double counting");
        var readers=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        long[] n=new long[2];
        Path bam=dir.resolve("unbiased.bam");
        try (var first=readers.open(keep); var second=readers.open(remap)) {
            var sources=List.of(first,second);
            var h=first.getFileHeader();var h2=second.getFileHeader();
            if (h.getSequenceDictionary().isEmpty() || !h.getSequenceDictionary().isSameDictionary(h2.getSequenceDictionary()))
                throw new IOException("The two original-read streams must share the same reference dictionary");
            var merger=new SamFileHeaderMerger(SAMFileHeader.SortOrder.coordinate,List.of(h,h2),false);
            var header=merger.getMergedHeader();
            header.setGroupOrder(SAMFileHeader.GroupOrder.none);
            header.setAttribute("SS",null);
            var factory=new SAMFileWriterFactory().setCreateIndex(true).setTempDirectory(dir.toFile());
            try (var writer=factory.makeBAMWriter(header,false,bam)) {
                for (int i=0;i<sources.size();i++) {
                    var reader=sources.get(i);
                    for (var record:reader) {
                        String rg=record.getStringAttribute("RG"),pg=record.getStringAttribute("PG");
                        if (rg!=null && merger.hasReadGroupCollisions()) {
                            String target=merger.getReadGroupId(reader.getFileHeader(),rg);
                            if (target==null) throw new IOException("Read has an undefined RG tag "+rg);
                            record.setAttribute("RG",target);
                        }
                        if (pg!=null && merger.hasProgramGroupCollisions()) {
                            String target=merger.getProgramGroupId(reader.getFileHeader(),pg);
                            if (target==null) throw new IOException("Read has an undefined PG tag "+pg);
                            record.setAttribute("PG",target);
                        }
                        record.setHeader(header);writer.addAlignment(record);n[i]++;
                    }
                }
            }
        }
        try (var merged=readers.open(bam)) {
            if (!merged.hasIndex() || merged.getFileHeader().getSortOrder()!=SAMFileHeader.SortOrder.coordinate)
                throw new IOException("Combined BAM failed its coordinate header or index check");
        }
        try (var t=VariantScoreAnalysis.output(dir,"merge-summary.tsv","stream","alignment_records")) {
            t.printRecord("keep_without_remapping",n[0]);t.printRecord("retained_after_remapping",n[1]);t.printRecord("combined",n[0]+n[1]);
        }
        manifest.put("keep_sha256",FollowupSupport.hash(keep));
        manifest.put("remap_keep_sha256",FollowupSupport.hash(remap));
    }
}

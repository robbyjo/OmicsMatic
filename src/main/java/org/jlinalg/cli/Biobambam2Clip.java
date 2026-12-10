/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BAMFileWriter;
import htsjdk.samtools.BAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Set;

final class Biobambam2Clip {
    private Biobambam2Clip() {}

    static final String HELP = """
        biobambam2 clip --bam FIND-TAGGED.bam --out NEW
          Apply bamadapterclip 2.0.79 to existing as/a3 marks. No mark leaves a record unchanged.
          Writes clipped.bam and clip-summary.tsv. Check WARNINGS.md for retained short records,
          previously clipped data or alignment and mate fields that need reassessment.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("help", "-h", "--help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("bam", "out"));
            return VariantScoreAnalysis.execute("biobambam2", "clip", opts, out, err, (dir, manifest, warnings) -> {
                Path input = Path.of(FollowupSupport.required(opts, "bam"));
                if (!Files.isRegularFile(input))
                    throw new VariantScoreAnalysis.Unavailable("Restore the tagged input BAM at " + input);
                String sha = FollowupSupport.hash(input);
                Path result = dir.resolve("clipped.bam");
                Biobambam2ClipRecord stats;
                try (var reader = SamReaderFactory.makeDefault().samRecordFactory(Biobambam2ClipRecord.RECORD_FACTORY)
                        .validationStringency(ValidationStringency.SILENT).open(input)) {
                    if (reader.type() != SamReader.Type.BAM_TYPE && reader.type() != SamReader.Type.BAM_CSI_TYPE)
                        throw new IOException("Expected binary BAM input. Convert the original alignments to BAM before clipping");
                    var header = reader.getFileHeader().clone();
                    var program = header.createProgramRecord();
                    program.setProgramName("OmicsMatic biobambam2 clip");
                    program.setProgramVersion("2.0.79-compatible");
                    try (var file = Files.newOutputStream(result)) {
                        BAMFileWriter.writeHeader(file, header);
                        try (var compressed = new BlockCompressedOutputStream(file, result);
                             var records = reader.iterator()) {
                            stats = new Biobambam2ClipRecord(header, compressed);
                            while (records.hasNext()) {
                                var record = records.next();
                                if (!(record instanceof BAMRecord bam)) throw new IOException("Input requires a BAM record");
                                stats.write(bam);
                            }
                        }
                    }
                }
                if (!sha.equals(FollowupSupport.hash(input))) throw new IOException("Input BAM changed during clipping");
                try (var t = VariantScoreAnalysis.output(dir, "clip-summary.tsv", "metric", "value")) {
                    t.printRecord("records", stats.records);
                    t.printRecord("list_tag_as", stats.listMarks);
                    t.printRecord("overlap_tag_a3", stats.overlapMarks);
                    t.printRecord("both_tags", stats.dualMarks);
                    t.printRecord("records_clipped", stats.clipped);
                    t.printRecord("bases_clipped", stats.removedBases);
                    t.printRecord("reverse_records_clipped", stats.reverseClipped);
                    t.printRecord("mapped_records_clipped", stats.mappedClipped);
                    t.printRecord("skipped_short_remainder", stats.unchangedShort);
                    t.printRecord("missing_qualities_clipped", stats.missingQuality);
                    t.printRecord("clipped_existing_qs_or_qq", stats.priorSavedTags);
                    t.printRecord("repeated_length_tags", stats.repeatedLengths);
                    t.printRecord("clipped_with_alignment_tags", stats.staleAux);
                }
                if (stats.records == 0) warnings.add("The BAM contains no alignment records. Check the input or selection.");
                else if (stats.listMarks == 0 && stats.overlapMarks == 0)
                    warnings.add("No as or a3 adapter lengths were present. Run bamadapterfind on the original reads if adapter detection is required.");
                if (stats.unchangedShort > 0)
                    warnings.add(stats.unchangedShort + " marked records were left intact because fewer than two bases would remain.");
                if (stats.repeatedLengths > 0)
                    warnings.add("Repeated as/a3 fields were found. The historical reader uses the first occurrence of each tag.");
                if (stats.priorSavedTags > 0)
                    warnings.add("Previously saved qs/qq fields were present. The historical program appends a new pair each time. Use the once-marked, unclipped input for a single clipping pass.");
                if (stats.missingQuality > 0)
                    warnings.add("BAM missing qualities were retained. The corresponding qq strings contain ASCII spaces and provide no measured base quality.");
                if (stats.mappedClipped > 0)
                    warnings.add("Mapped records were hard-clipped. Reassess coordinate sort order, alignment tags and mate positions/insert sizes before downstream analysis; the historical operation leaves those tags and mate fields intact.");
                manifest.put("input_bam_sha256", sha);
                manifest.put("biobambam2_commit", "573881d07528c8710b73cd773d0a3253efda1c4a");
                manifest.put("operation", "bamadapterclip 2.0.79 from existing as/a3 marks");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See biobambam2 clip --help.");
            return 2;
        }
    }
}

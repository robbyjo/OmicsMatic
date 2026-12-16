/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Streaming position/count filter for Hornet-generated remapping IDs. */
final class HornetRemapFilter {
    static final Set<String> OPTIONS=Set.of("to-remap","remapped","paired","single-end-policy","out");
    static final String HELP="""
            hornet-remap filter --to-remap ORIGINAL.to.remap.bam --remapped NAME_SORTED.bam --out NEW
              [--paired true|false] [--single-end-policy upstream|one-record]
              Writes original records to remap.keep.bam when the required number of alternate alignments
              returns to the encoded chromosome and zero-based position, using only M, N and S CIGAR operations.
              Sort remapped SAM/BAM in numeric read-name order (samtools sort -n). Preserve extraction
              order in --to-remap. For single-end data, upstream reproduces the historical extra advance
              after a rejected original; one-record corrects that indexing.
            """;
    private HornetRemapFilter() {}

    private record Id(long serial,String contig,int left,int right,long alternatives) {
        static Id parse(String text,boolean paired) throws IOException {
            String[] f=text.split(":",-1);
            if (!(f.length==5 || (!paired && f.length==4)) || f[1].isEmpty())
                throw new IOException("Bad Hornet remapping ID "+text+". Preserve the FASTQ names emitted by extraction");
            try {
                long serial=Long.parseLong(f[0]),n=Long.parseLong(f[f.length-1]);
                int left=Integer.parseInt(f[2]),right=f.length==5 ? Integer.parseInt(f[3]) : left;
                if (serial<1 || n<1 || n>Long.MAX_VALUE/2 || left<0 || right<left) throw new NumberFormatException();
                return new Id(serial,f[1],left,right,n);
            } catch (NumberFormatException ex) {
                throw new IOException("Invalid serial, start or alternative count in Hornet ID "+text,ex);
            }
        }
        boolean matches(SAMRecord r,boolean paired) throws IOException {
            int expected=paired && r.getReadNegativeStrandFlag() ? right : left;
            if (r.getReferenceIndex()==SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX ||
                    r.getAlignmentStart()-1!=expected || !contig.equals(r.getReferenceName())) return false;
            // A placed unmapped mate can retain RNAME/POS and have CIGAR "*".
            // pysam exposes an empty operator list, which passes Hornet's loop.
            if (r.getCigar()==null) return true;
            for (var element:r.getCigar().getCigarElements()) {
                var op=element.getOperator();
                if (op!=CigarOperator.M && op!=CigarOperator.N && op!=CigarOperator.S) return false;
            }
            return true;
        }
    }

    private static final class Group {
        final Id id;
        long records,matching;
        Group(Id id) { this.id=id; }
    }

    private static final class Filter {
        final SAMRecordIterator originals;
        final SAMFileWriter out;
        final boolean paired,sourceSingle;
        long nextId=1, accepted,written,groups,remapped,positionMatches,extraOriginals,
             noOriginal,extraAlignments,gaps,lastId,placedEmptyCigars;
        Filter(SAMRecordIterator originals,SAMFileWriter out,boolean paired,boolean sourceSingle) {
            this.originals=originals; this.out=out; this.paired=paired; this.sourceSingle=sourceSingle;
        }
        void consume(Group group) throws IOException {
            long id=group.id.serial();
            gaps+=id-lastId-1;
            lastId=id;
            groups++;
            remapped+=group.records;
            positionMatches+=group.matching;
            if (group.matching==0) return;

            // The original script walks up to the last matching alignment. A failed
            // unit consumes two records even for single-end data when a later match exists.
            while (nextId<id && originals.hasNext()) {
                originals.next();
                if ((paired || sourceSingle) && originals.hasNext()) {
                    originals.next();
                    if (sourceSingle) extraOriginals++;
                }
                nextId++;
            }
            if (!originals.hasNext()) {
                noOriginal++;
                return;
            }
            long expected=group.id.alternatives()*(paired ? 2 : 1);
            if (group.matching!=expected) return;
            if (group.records>expected) extraAlignments++;
            out.addAlignment(originals.next());
            written++;
            if (paired) {
                if (!originals.hasNext()) throw new IOException("Original BAM ended before the mate of accepted Hornet unit "+id);
                out.addAlignment(originals.next());
                written++;
            }
            accepted++;
            nextId++;
        }
        void warnings(List<String> warnings) {
            if (placedEmptyCigars!=0) warnings.add("Hornet counted "+placedEmptyCigars+
                    " position-matching alignments with CIGAR *. The original script iterates an empty operator list on these records. See filter-summary.tsv.");
            if (extraOriginals!=0) warnings.add("Hornet's upstream single-end filter advanced over "+extraOriginals+
                    " additional original records after rejected IDs. Later IDs may select different original reads. Inspect remap.keep.bam or rerun with --single-end-policy one-record.");
            if (noOriginal!=0) warnings.add(noOriginal+" Hornet IDs with position-matching alignments extend beyond the available original records. Confirm extraction order, paired mode and single-end policy.");
            if (extraAlignments!=0) warnings.add(extraAlignments+" retained IDs also had extra alignments. The original filter compares the number of qualifying records to the encoded count; alternate sequences share a read name.");
        }
    }

    static Path input(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new NoSuchFileException(path.toString());
        return path;
    }
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path original=input(opts,"to-remap"),remap=input(opts,"remapped");
        boolean paired=FollowupSupport.bool(opts,"paired",false);
        String policy=opts.getOrDefault("single-end-policy","upstream");
        if (!Set.of("upstream","one-record").contains(policy) || (paired && opts.containsKey("single-end-policy")))
            throw new IOException("Use --single-end-policy upstream or one-record for a single-end filter invocation only");
        var readers=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        Filter filter;
        try (var orig=readers.open(original); var aligned=readers.open(remap);
                var it=orig.iterator(); var a=aligned.iterator();
                var bam=new HornetRemapBamWriter(dir.resolve("remap.keep.bam"),orig.getFileHeader())) {
            if (!a.hasNext() || !it.hasNext())
                throw new IOException("Hornet's original filter requires a record in both input streams. Check extraction, alignment and name sorting; the extraction keep BAM contains the no-overlap reads");
            filter=new Filter(it,bam,paired,!paired && policy.equals("upstream"));
            Group current=null;
            while(a.hasNext()) {
                SAMRecord r=a.next();
                Id id=Id.parse(r.getReadName(),paired);
                if (current==null || id.serial()!=current.id.serial()) {
                    if (current!=null) {
                        if (id.serial()<current.id.serial()) throw new IOException("Remapped serial IDs decrease at "+r.getReadName()+". Use samtools sort -n on the remapped BAM");
                        filter.consume(current);
                    }
                    current=new Group(id);
                } else if (!id.equals(current.id)) throw new IOException("Conflicting position or alternate count for Hornet ID "+id.serial());
                current.records++;
                if (id.matches(r,paired)) {
                    current.matching++;
                    if (r.getCigar()==null || r.getCigar().isEmpty()) filter.placedEmptyCigars++;
                }
            }
            filter.consume(current);
        }
        filter.warnings(warnings);
        try (var t=VariantScoreAnalysis.output(dir,"filter-summary.tsv","metric","value")) {
            t.printRecord("observed_remap_ids",filter.groups);
            t.printRecord("gaps_before_last_observed_id",filter.gaps);
            t.printRecord("remapped_alignment_records",filter.remapped);
            t.printRecord("alignments_matching_position_and_cigar",filter.positionMatches);
            t.printRecord("position_matches_with_empty_cigar",filter.placedEmptyCigars);
            t.printRecord("original_units_retained",filter.accepted);
            t.printRecord("original_alignment_records_written",filter.written);
            t.printRecord("extra_original_records_advanced_in_upstream_single_end",filter.extraOriginals);
            t.printRecord("matching_ids_beyond_available_originals",filter.noOriginal);
            t.printRecord("retained_ids_with_additional_alignments",filter.extraAlignments);
        }
        manifest.put("paired_filter",paired);
        if (!paired) manifest.put("single_end_policy",policy);
        manifest.put("original_sha256",FollowupSupport.hash(original));
        manifest.put("remapped_sha256",FollowupSupport.hash(remap));
    }
}

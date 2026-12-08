/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

final class BwaMethAudit {
    private BwaMethAudit() {}

    static Map<String,Integer> reference(Path file) throws IOException {
        var dictionary = new LinkedHashMap<String,Integer>();
        try (var reader=Files.newBufferedReader(file)) {
            String id=null;
            long length=0;
            for (String line;(line=reader.readLine())!=null;) {
                if (line.startsWith(">")) {
                    if (id!=null) put(dictionary,id,length);
                    id=line.substring(1).strip().split("\\s+",2)[0];
                    length=0;
                } else {
                    if (id==null || line.chars().anyMatch(Character::isWhitespace))
                        throw new IOException("Invalid FASTA sequence before its header or with embedded whitespace");
                    length+=line.length();
                }
            }
            if (id!=null) put(dictionary,id,length);
        }
        if (dictionary.isEmpty()) throw new IOException("Empty reference FASTA");
        return dictionary;
    }

    private static void put(Map<String,Integer> dict,String id,long length) throws IOException {
        if (id.indexOf(':')>=0)
            throw new IOException("Original BWA-meth 0.2.2 truncates colon-containing contig IDs in its output header (" + id
                    + "). Rename these contigs consistently in the reference and annotations and rebuild the index");
        if (id.startsWith("r") || id.startsWith("f"))
            throw new IOException("Original BWA-meth 0.2.2 strips all leading lowercase r/f letters from mapped contig IDs and can assign records to another real chromosome ("
                    + id + "). Rename these contigs consistently in the reference and annotations and rebuild the index");
        if (id.isEmpty() || length==0 || length>Integer.MAX_VALUE || dict.putIfAbsent(id,(int)length)!=null)
            throw new IOException("Reference needs nonempty contigs with distinct SAM identifiers and supported lengths: " + id);
    }

    static void index(Path dir,Map<String,Integer> dict) throws IOException {
        for (String filename : BwaMethOriginal.INDEX) {
            Path file=dir.resolve(filename);
            if (!Files.exists(file)) throw new NoSuchFileException("Missing BWA index component " + filename + ". Rerun bwa-meth index");
            if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Invalid or empty BWA index component " + filename);
        }
        long total=2L*dict.values().stream().mapToLong(Integer::longValue).sum();
        try (var ann=Files.newBufferedReader(dir.resolve(BwaMethOriginal.CONVERTED+".ann"))) {
            String header=ann.readLine();
            String[] h=header==null ? new String[0] : header.trim().split("\\s+");
            if (h.length<3 || !h[0].equals(Long.toString(total)) || !h[1].equals(Long.toString(2L*dict.size())))
                throw new IOException("BWA .ann header disagrees with doubled reference dimensions");
            long offset=0;
            for (var item : dict.entrySet()) for (String strand : List.of("r","f")) {
                String label=ann.readLine(),range=ann.readLine();
                String[] a=label==null ? new String[0] : label.trim().split("\\s+",3);
                String[] b=range==null ? new String[0] : range.trim().split("\\s+");
                if (a.length<2 || !a[1].equals(strand+item.getKey()) || b.length!=3
                        || !b[0].equals(Long.toString(offset)) || !b[1].equals(item.getValue().toString()))
                    throw new IOException("BWA .ann contig order, name or length disagrees with the doubled input reference");
                offset+=item.getValue();
            }
            if (ann.readLine()!=null) throw new IOException("Unexpected extra BWA index contig");
        }
        if (Files.size(dir.resolve(BwaMethOriginal.CONVERTED+".pac"))!=total/4+2)
            throw new IOException("BWA packed reference size disagrees with the index dictionary");
    }

    record Read(String header,String name,String sequence,String quality) {}
    private static final class Reads implements AutoCloseable {
        private final BufferedReader reader;
        Reads(Path file) throws IOException {
            InputStream raw=Files.newInputStream(file);
            try {
                reader=new BufferedReader(new InputStreamReader(BismarkFastqs.gzip(file)?new GZIPInputStream(raw):raw,StandardCharsets.US_ASCII));
            } catch(IOException|RuntimeException exception) { raw.close();throw exception; }
        }
        Read next() throws IOException {
            String header=reader.readLine();
            if (header==null) return null;
            String seq=reader.readLine(),plus=reader.readLine(),qual=reader.readLine();
            if (!header.startsWith("@") || header.length()<2 || seq==null || seq.isEmpty() || plus==null || !plus.startsWith("+")
                    || qual==null || seq.length()!=qual.length() || !qual.chars().allMatch(c->c>=33 && c<=126))
                throw new IOException("Invalid or truncated four-line FASTQ record: " + header);
            String raw=header.substring(1).split(" ",2)[0];
            String name=raw.replaceFirst("(_R[12]|/[12])$","");
            return new Read(raw,name,seq.toUpperCase(Locale.ROOT),qual);
        }
        @Override public void close() throws IOException {reader.close();}
    }

    static void layout(Path first,Path second,boolean interleaved) throws IOException {
        try (var reads=new Reads(first)) {
            Read r=reads.next(),next=reads.next();
            if (r==null) throw new IOException("No reads in the first FASTQ");
            boolean detected=next!=null && r.header.equals(next.header);
            if (detected!=interleaved) throw new IOException(detected
                    ? "BWA-meth 0.2.2 detects an interleaved lane in read1. Supply that one file with --interleaved true"
                    : "BWA-meth 0.2.2 cannot detect the declared interleaved FASTQ from its first two headers. Supply separate mate files");
            if (second!=null) try (var mate=new Reads(second)) {
                Read p=mate.next();
                if (p==null || !p.name.equals(r.name)) throw new IOException("First paired FASTQ names disagree or the second lane is empty");
            }
        }
    }

    private static void compareRead(SAMRecord row,Read read) throws IOException {
        if (read==null || !row.getReadName().equals(read.name)) throw new IOException("Input FASTQ and primary SAM names/order disagree at " + row.getReadName());
        String sequence=read.sequence;
        String quality=row.getReadNegativeStrandFlag() ? new StringBuilder(read.quality).reverse().toString() : read.quality;
        if (!row.getReadUnmappedFlag()) {
            if (row.getReadNegativeStrandFlag()) {
                var reversed=new StringBuilder(sequence.length());
                for (int i=sequence.length()-1;i>=0;i--) reversed.append(switch(sequence.charAt(i)) {
                    case 'A' -> 'T'; case 'T' -> 'A'; case 'C' -> 'G'; case 'G' -> 'C'; default -> sequence.charAt(i);
                });
                sequence=reversed.toString();
            }
            var cigar=row.getCigar().getCigarElements();
            int left=cigar.get(0).getOperator()==CigarOperator.H ? cigar.get(0).getLength() : 0;
            var last=cigar.get(cigar.size()-1);
            int right=last.getOperator()==CigarOperator.H ? last.getLength() : 0;
            if (left+right>sequence.length()) throw new IOException("Primary CIGAR clips beyond original FASTQ read length");
            sequence=sequence.substring(left,sequence.length()-right);
            quality=quality.substring(left,quality.length()-right);
        }
        if (!quality.equals(row.getBaseQualityString())) throw new IOException("Primary alignment quality differs from FASTQ in alignment orientation at " + row.getReadName());
        if (!sequence.equals(row.getReadString())) throw new IOException("Primary alignment lost the original pre-conversion sequence at " + row.getReadName());
    }

    static Map<String,Object> alignment(Path file,Map<String,Integer> dict,Path first,Path second,boolean interleaved,boolean sorted) throws IOException {
        if (sorted && BlockCompressedInputStream.checkTermination(file)!=BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Truncated coordinate-sorted BAM (missing BGZF terminator)");
        try (var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                     .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS).open(file);
             var r1=first==null?null:new Reads(first); var r2=second==null?null:new Reads(second)) {
            var header=reader.getFileHeader();
            var found=new LinkedHashMap<String,Integer>();
            for (var seq:header.getSequenceDictionary().getSequences()) found.put(seq.getSequenceName(),seq.getSequenceLength());
            if (!found.equals(dict) || !new ArrayList<>(found.keySet()).equals(new ArrayList<>(dict.keySet())))
                throw new IOException("Output SAM dictionary differs from the original unconverted reference");
            if (header.getProgramRecords().stream().noneMatch(p -> "bwa-meth".equals(p.getProgramName()) && "0.2.2".equals(p.getProgramVersion())))
                throw new IOException("Missing bwa-meth 0.2.2 program identity in alignment header");
            if (sorted && header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate) throw new IOException("Missing BAM coordinate sort order");
            long rows=0,primary=0,mapped=0,fwd=0,rev=0,qcfail=0,unmappedReverse=0,symmetricQuality=0;
            String lastName=null;
            SAMRecord lastRecord=null;
            var comparator=new SAMRecordCoordinateComparator();
            MessageDigest digest=MessageDigest.getInstance("SHA-256");
            BigInteger checksum=BigInteger.ZERO;
            BigInteger mask=BigInteger.ONE.shiftLeft(256).subtract(BigInteger.ONE);
            for (var row:reader) {
                rows++;
                String yc=row.getStringAttribute("YC");
                if (!"CT".equals(yc) && !"GA".equals(yc)) throw new IOException("Missing or invalid per-read YC conversion tag");
                if (!row.getReadUnmappedFlag()) {
                    String yd=row.getStringAttribute("YD");
                    if ("f".equals(yd)) fwd++;
                    else if ("r".equals(yd)) rev++;
                    else throw new IOException("Missing or invalid mapped YD strand tag");
                    Integer length=dict.get(row.getReferenceName());
                    if (length==null || row.getAlignmentStart()<1 || row.getAlignmentEnd()>length)
                        throw new IOException("Mapped alignment outside the original human reference");
                    mapped++;
                }
                if (row.getReadUnmappedFlag() && row.getReadNegativeStrandFlag()) {
                    unmappedReverse++;
                    String qualities=row.getBaseQualityString();
                    if (new StringBuilder(qualities).reverse().toString().equals(qualities)) symmetricQuality++;
                }
                if (row.getReadFailsVendorQualityCheckFlag()) qcfail++;
                if (!row.isSecondaryOrSupplementary()) {
                    if (r1!=null) {
                        boolean paired=r2!=null || interleaved;
                        boolean mate2=paired && (primary&1)!=0;
                        if (row.getReadPairedFlag()!=paired || (paired && (row.getFirstOfPairFlag()==mate2 || row.getSecondOfPairFlag()!=mate2))
                                || !yc.equals(mate2?"GA":"CT"))
                            throw new IOException("Primary SAM mate flags or conversion disagree with the declared FASTQ layout");
                        var read=mate2 && r2!=null ? r2.next() : r1.next();
                        compareRead(row,read);
                        if (mate2 && !row.getReadName().equals(lastName)) throw new IOException("Paired names differ within input fragment");
                        lastName=row.getReadName();
                    }
                    primary++;
                }
                if (sorted && lastRecord!=null && comparator.fileOrderCompare(lastRecord,row)>0) throw new IOException("BAM alignment coordinates regress");
                if (sorted) lastRecord=row;
                checksum=checksum.add(new BigInteger(1,digest.digest(row.getSAMString().getBytes(StandardCharsets.UTF_8)))).and(mask);
            }
            if (primary==0 || (r1!=null && (r1.next()!=null || (r2!=null && r2.next()!=null)
                    || ((r2!=null || interleaved) && (primary&1)!=0)))) throw new IOException("Output omits original FASTQ reads or a mate");
            Map<String,Object> metrics=new LinkedHashMap<>();
            metrics.put("records",rows);metrics.put("primary",primary);metrics.put("mapped",mapped);
            metrics.put("mapped_forward_reference",fwd);metrics.put("mapped_reverse_reference",rev);metrics.put("qc_failed",qcfail);
            metrics.put("unmapped_reverse",unmappedReverse);
            metrics.put("unmapped_reverse_symmetric_quality",symmetricQuality);
            metrics.put("record_multiset_sha256_sum",String.format(Locale.ROOT,"%064x",checksum));
            return metrics;
        } catch(SAMException | IllegalArgumentException e) { throw new IOException("Invalid complete alignment: " + e.getMessage(),e); }
        catch (NoSuchAlgorithmException e) { throw new AssertionError(e); }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole original BAM/reference and explicit concat-header contracts. */
final class BismarkBams {
    private BismarkBams() { }
    record Inspection(long records,long mapped,String canonicalRecordsSha256,List<String> sqRg,String originalHeader) { }
    static Inspection inspect(Path file,SAMSequenceDictionary reference,long maximum,Runnable check)throws IOException {
        if(htsjdk.samtools.util.BlockCompressedInputStream.checkTermination(file)!=htsjdk.samtools.util.BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)throw new IOException("Original source BAM lacks its complete BGZF terminator; no prefix admitted");
        try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT).enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS).open(file)) {
            var supplied=new TreeMap<String,Integer>();for(var sequence:reader.getFileHeader().getSequenceDictionary().getSequences())if(supplied.put(sequence.getSequenceName(),sequence.getSequenceLength())!=null)throw new IOException("Duplicate source BAM reference name");
            var expected=new TreeMap<String,Integer>();for(var sequence:reference.getSequences())expected.put(sequence.getSequenceName(),sequence.getSequenceLength());if(!supplied.equals(expected))throw new IOException("Whole original BAM/reference population differs");
            String header=reader.getFileHeader().getSAMString();List<String> sqRg=header.lines().filter(line->line.startsWith("@SQ\t")||line.startsWith("@RG\t")).toList();
            java.security.MessageDigest digest;try{digest=java.security.MessageDigest.getInstance("SHA-256");}catch(java.security.NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}
            long records=0,mapped=0;for(SAMRecord row:reader) {
                check.run();if(records==maximum)throw new IOException("Whole source BAM exceeds declared record capacity; no prefix admitted");records=Math.addExact(records,1);
                if(!row.getReadUnmappedFlag()){mapped=Math.addExact(mapped,1);var sequence=reference.getSequence(row.getReferenceName());if(sequence==null||row.getAlignmentStart()<1||row.getAlignmentEnd()>sequence.getSequenceLength())throw new IOException("Source BAM alignment lies outside the complete original reference");}
                digest.update(row.getSAMString().getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
            return new Inspection(records,mapped,HexFormat.of().formatHex(digest.digest()),List.copyOf(sqRg),header);
        }catch(SAMException|ArithmeticException invalid){throw new IOException("Original complete BAM validation failed",invalid);}
    }
    static void identicalConcatHeaders(List<Inspection> inputs)throws IOException {
        if(inputs.isEmpty())throw new IOException("No original BAMs declared for concatenation");var header=inputs.get(0).sqRg;
        for(var input:inputs)if(!header.equals(input.sqRg))throw new IOException("FIRST_HEADER_WITH_IDENTICAL_SQ_RG requires identical ordered original SQ/RG records; no header/identifier repair");
    }
    static Map<String,Object> summary(Inspection value){return Map.of("records",value.records,"mapped",value.mapped,"canonical_records_sha256",value.canonicalRecordsSha256);}
}

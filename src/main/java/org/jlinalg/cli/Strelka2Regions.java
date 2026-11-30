/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.seekablestream.SeekableFileStream;
import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;

/** Whole original zero-based BED scan and independent per-contig Tabix population replay.
 * No interval is merged, padded, repaired or dropped. This does not prove every
 * subinterval/index algorithm or reinterpret Strelka's indel boundary behavior.
 */
final class Strelka2Regions {
    private Strelka2Regions() { }
    private static MessageDigest digest(){try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    static Map<String,Object> inspect(Path bed,Path index,SAMSequenceDictionary reference,long maximum,Runnable check)throws IOException {
        if(maximum<1)throw new IllegalArgumentException("Positive complete BED-record capacity required");
        var hashes=new LinkedHashMap<String,MessageDigest>();var counts=new TreeMap<String,Long>();
        for(var contig:reference.getSequences()){hashes.put(contig.getSequenceName(),digest());counts.put(contig.getSequenceName(),0L);}
        long records=0,comments=0,blanks=0;int previousContig=-1;long previousStart=-1;var closedContigs=new HashSet<Integer>();
        try(var compressed=new BlockCompressedInputStream(bed.toFile());var lines=new BufferedReader(new InputStreamReader(compressed,StandardCharsets.UTF_8))) {
            compressed.setCheckCrcs(true);String line;
            while((line=lines.readLine())!=null) {
                check.run();if(line.isEmpty()){blanks++;continue;}if(line.startsWith("#")){comments++;continue;}
                if(records==maximum)throw new IOException("Complete declared target BED exceeds record capacity; no prefix admitted");
                String[] fields=line.split("\t",-1);if(fields.length<3||!fields[1].matches("[0-9]+")||!fields[2].matches("[0-9]+"))throw new IOException("Original target BED requires literal contig and zero-based tab-delimited integer coordinates");
                int contig=reference.getSequenceIndex(fields[0]);long start=Long.parseLong(fields[1]),end=Long.parseLong(fields[2]);
                if(contig<0||start>=end||end>reference.getSequence(contig).getSequenceLength())throw new IOException("Original target BED interval is outside the literal complete reference");
                if(contig!=previousContig&&previousContig>=0)closedContigs.add(previousContig);
                if(closedContigs.contains(contig)||contig==previousContig&&start<previousStart)throw new IOException("Original target BED contigs are interleaved or coordinates are unsorted");
                previousContig=contig;previousStart=start;hashes.get(fields[0]).update((line+"\n").getBytes(StandardCharsets.UTF_8));counts.merge(fields[0],1L,Math::addExact);records++;
            }
        }catch(RuntimeException bad){throw new IOException("Complete target BED geometry/CRC/coordinate contract refused",bad);}
        // HTSJDK's TabixReader local-file constructor can leak its internally
        // opened index stream on malformed input. Parse the complete TBI first
        // through an explicitly owned stream, before invoking that constructor.
        try(var compressedIndex=new BlockCompressedInputStream(index.toFile())) {
            compressedIndex.setCheckCrcs(true);var parsed=new htsjdk.tribble.index.tabix.TabixIndex(compressedIndex);var format=parsed.getFormatSpec();
            if((format.flags&0x10000)==0||format.sequenceColumn!=1||format.startPositionColumn!=2||format.endPositionColumn!=3)throw new IOException("Original target Tabix preset is not zero-based BED3");
            while(compressedIndex.read()!=-1)check.run();
        }catch(RuntimeException bad){throw new IOException("Malformed original complete target TBI refused before unsafe index construction",bad);}
        try(var stream=new SeekableFileStream(bed.toFile());var reader=new TabixReader(bed.toString(),index.toString(),stream)) {
            for(var contig:reference.getSequences()) {
                check.run();var observed=digest();long count=0;var iterator=reader.query(contig.getSequenceName(),0,contig.getSequenceLength());
                if(iterator!=null){String line;while((line=iterator.next())!=null){check.run();if(++count>maximum)throw new IOException("Whole target Tabix population exceeds capacity");observed.update((line+"\n").getBytes(StandardCharsets.UTF_8));}}
                if(count!=counts.get(contig.getSequenceName())||!Arrays.equals(observed.digest(),hashes.get(contig.getSequenceName()).digest()))throw new IOException("Original target Tabix index does not reproduce complete ordered per-contig BED population");
            }
        }catch(RuntimeException bad){throw new IOException("Complete original target Tabix population contract refused",bad);}
        return Map.of("records",records,"comments",comments,"blank_lines",blanks,"per_contig_records",counts,"complete_per_contig_index_population_verified",true,"coordinates","zero_based_half_open","intervals_modified",false,"every_possible_subinterval_index_proven",false);
    }
}

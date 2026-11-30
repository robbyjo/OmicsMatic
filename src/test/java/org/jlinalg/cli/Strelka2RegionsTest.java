/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.bed.BEDCodec;
import htsjdk.tribble.index.IndexFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import java.io.IOException;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class Strelka2RegionsTest {
    @TempDir Path temp;
    final SAMSequenceDictionary reference=new SAMSequenceDictionary(List.of(new SAMSequenceRecord("chr1",100),new SAMSequenceRecord("chr2",100)));
    Path bed(String text)throws Exception {
        Path p=temp.resolve("targets.bed.gz");try(var out=new BlockCompressedOutputStream(p.toFile())){out.write(text.getBytes(java.nio.charset.StandardCharsets.UTF_8));}
        IndexFactory.createTabixIndex(p,new BEDCodec(),(SAMSequenceDictionary)null).writeBasedOnFeaturePath(p);return p;
    }
    Map<String,Object> inspect(Path p,long maximum)throws Exception{return Strelka2Regions.inspect(p,Path.of(p+".tbi"),reference,maximum,()->{});}
    @Test void completeOverlappingIntervalsStaySeparateAndIndexed()throws Exception {
        var p=bed("chr1\t0\t10\nchr1\t5\t20\nchr2\t90\t100\n");byte[] before=Files.readAllBytes(p);var r=inspect(p,3);
        assertEquals(3L,r.get("records"));assertEquals(true,r.get("complete_per_contig_index_population_verified"));assertEquals(false,r.get("intervals_modified"));assertArrayEquals(before,Files.readAllBytes(p));
    }
    @Test void tabixChromosomeOrderDoesNotHaveToMatchFastaOrder()throws Exception {
        var p=bed("chr2\t0\t10\nchr1\t0\t20\n");assertEquals(2L,inspect(p,2).get("records"));
    }
    @Test void wholeRecordCapacityRefusesPrefix()throws Exception {
        var p=bed("chr1\t0\t10\nchr1\t20\t30\n");assertThrows(IOException.class,()->inspect(p,1));
    }
    @Test void corruptIndexIsRefusedWithoutLeakingWindowsHandles()throws Exception {
        var p=bed("chr1\t0\t10\n");Path index=Path.of(p+".tbi");Files.write(index,new byte[]{1,2,3,4});assertThrows(IOException.class,()->inspect(p,1));Files.delete(index);assertFalse(Files.exists(index));
    }
    @Test void declaredReferenceBoundsCannotBeRepaired()throws Exception {
        var p=bed("chr1\t90\t101\n");assertThrows(IOException.class,()->inspect(p,1));
    }
    @Test void headerOnlyTargetFileRemainsExplicitlyEmpty()throws Exception {
        var p=bed("#explicit empty authored target file\n");var r=inspect(p,1);assertEquals(0L,r.get("records"));assertEquals(1L,r.get("comments"));
    }
    @Test void suppliedContigAliasIsNotRenamed()throws Exception {
        var p=bed("1\t0\t10\n");assertThrows(IOException.class,()->inspect(p,1));
    }
}

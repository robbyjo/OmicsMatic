/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class YakDatabaseTest {
    @TempDir Path root;

    private Path text(String name, String content) throws IOException {
        return Files.writeString(root.resolve(name),content);
    }

    private Map<Long,Integer> counts(Path file) throws IOException {
        var observed = new HashMap<Long,Integer>();
        YakDatabase.inspect(file,observed::put);
        return observed;
    }

    private static long hash(String kmer) {
        long[] result = new long[1];
        YakKmers.scan(kmer,kmer.length(),(end,hash) -> result[0] = hash);
        return result[0];
    }

    @Test void exactCountsSaturateAndBreakAtAmbiguousBases() throws Exception {
        var db = new YakDatabase(3,10);
        Path database = root.resolve("parent.yak");
        Path reads = text("input",">read1\n" + "A".repeat(1200) + "NTTTNCGc\n");
        db.count(reads,null,0,4,database);
        assertEquals(Map.of(hash("AAA"),1023,hash("CGC"),1),counts(database));
        assertEquals(hash("CGC"),hash("GCG"));
        assertEquals(3,YakDatabase.inspect(database,null).k());
    }

    @Test void twoPassCountsComeFromRecountFileAndDropSingletons() throws Exception {
        Path reads = text("reads",">first\nAAANAAANCACNCACNGCANGCA\n");
        Path second = text("second",">second\nTTTNTTTNTTTNCACNGCANGCA\n");
        for (int bloom : List.of(1,20)) {
            Path db = root.resolve("bloom-" + bloom);
            new YakDatabase(3,10).count(reads,second,bloom,4,db);
            assertEquals(Map.of(hash("AAA"),3,hash("GCA"),2),counts(db));
        }
    }

    @Test void gzipMultilineFastqAndMalformedQuality() throws Exception {
        Path gz = root.resolve("reads-without-suffix");
        try (var out = new GZIPOutputStream(Files.newOutputStream(gz))) {
            out.write("@r one\nACG\nTA\n+\n+++\n@@\n@r2\nCCC\n+\n###\n".getBytes(java.nio.charset.StandardCharsets.US_ASCII));
        }
        var seen = new LinkedHashMap<String,String>();
        YakSequences.read(gz,seen::put);
        assertEquals(Map.of("r","ACGTA","r2","CCC"),seen);
        assertThrows(IOException.class,() -> YakSequences.read(text("bad","@r\nACG\n+\n!!\n"),seen::put));
    }

    @Test void longKAcceptsAllWidthsAndClearsAtUnknownBases() {
        String dna = "ATGCACGTACGCTTAGCTAGGCTTAGGCTAAGCGTGCTACTGATGCTAGTCAGTACCATGGTA";
        String reverse = new StringBuilder(dna).reverse().toString().chars().collect(StringBuilder::new,
                (b,c) -> b.append("TGCA".charAt("ACGT".indexOf(c))),StringBuilder::append).toString();
        for (int k : List.of(1,31,32,47,62,63)) {
            var forward = new ArrayList<Long>();
            var backward = new ArrayList<Long>();
            YakKmers.scan(dna,k,(end,h) -> forward.add(h));
            YakKmers.scan(reverse,k,(end,h) -> backward.add(h));
            Collections.reverse(backward);
            assertEquals(forward,backward);
            var doubled = new ArrayList<Long>();
            YakKmers.scan(dna+"N"+dna,k,(end,h) -> doubled.add(h));
            var expected = new ArrayList<>(forward);
            expected.addAll(forward);
            assertEquals(expected,doubled);
        }
    }

    @Test void rejectsMalformedOrIncompatibleParentDatabase() throws Exception {
        Path reads = text("reads",">a\nacgtacgt\n");
        Path p = root.resolve("p"), m = root.resolve("m");
        new YakDatabase(3,10).count(reads,null,0,4,p);
        new YakDatabase(4,10).count(reads,null,0,4,m);
        assertThrows(IOException.class,() -> YakDatabase.parents(p,m,2,5));
        Files.write(p,new byte[]{1},StandardOpenOption.APPEND);
        assertThrows(IOException.class,() -> YakDatabase.inspect(p,null));
    }
}

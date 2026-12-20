/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.TreeMap;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class JellyfishLocusTest {
    @TempDir Path tmp;

    private Path output() { return tmp.resolve("counts.tsv"); }

    private JellyfishLocus.Stats project(int k, int width, Map<String,Long> counts,
                                         String reference, String haplotypes) throws IOException {
        Path jf = tmp.resolve("fixture.jf");
        try (var writer = new JellyfishDatabase.Writer(jf,k,width)) {
            for (var word : new TreeMap<>(counts).entrySet())
                writer.append(JellyfishWords.encode(word.getKey()), word.getValue());
        }
        Path target = Files.writeString(tmp.resolve("ref.fa"),reference);
        Path query = haplotypes == null ? null : Files.writeString(tmp.resolve("haps.fa"),haplotypes);
        try (var db = JellyfishDatabase.open(jf)) {
            return JellyfishLocus.write(db,target,query,output());
        }
    }

    @Test void repeatedReverseComplementsAndNovelHaplotypes() throws IOException {
        var stats = project(3,2,Map.of("AAA",9L,"ACG",5L),">ref target\naC\ngT\n",
                ">first\nCGTT\n>second\nTTT\n>short\nAC\n");
        assertEquals(new JellyfishLocus.Stats(5,0,1,0,3,0),stats);
        assertEquals(List.of(
                "role\tid\tstart0\tcanonical_kmer\traw_count\teffective_count\tlocal_multiplicity\toff_target_count\tmasked",
                "reference\tref\t0\tACG\t5\t5\t2\t3\tfalse",
                "reference\tref\t1\tACG\t5\t5\t2\t3\tfalse",
                "haplotype\tfirst\t0\tACG\t5\t5\t2\t3\tfalse",
                "haplotype\tfirst\t1\tAAC\t0\t1\t0\t1\tfalse",
                "haplotype\tsecond\t0\tAAA\t9\t9\t0\t9\tfalse"),Files.readAllLines(output()));
    }

    @ParameterizedTest
    @CsvSource({"1,255,255,255","2,65535,65535,65535","3,70000,70000,65535","4,4294967295,4294967295,65535"})
    void saturatedSentinelIsNeverDecremented(int width,long count,long stored,int cap) throws IOException {
        var stats = project(3,width,Map.of("AAA",count),">ref\nAAAA\n",">hap\nTTT\n");
        assertEquals(new JellyfishLocus.Stats(3,0,0,3,1,0),stats);
        assertEquals("haplotype\thap\t0\tAAA\t"+stored+"\t"+cap+"\t2\t"+cap+"\tfalse",
                Files.readAllLines(output()).get(3));
    }

    @Test void maskedFirstOccurrenceSeedsAZeroForTheSubstitutedKey() throws IOException {
        var stats = project(3,2,Map.of("AAA",7L),">ref\nNAAA\n",">hap\nTTT\n");
        assertEquals(new JellyfishLocus.Stats(3,1,0,0,1,0),stats);
        var rows = Files.readAllLines(output());
        assertEquals("reference\tref\t0\tAAA\t7\t0\t2\t0\ttrue",rows.get(1));
        assertEquals("reference\tref\t1\tAAA\t7\t7\t2\t0\tfalse",rows.get(2));
        assertEquals("haplotype\thap\t0\tAAA\t7\t7\t2\t0\tfalse",rows.get(3));
    }

    @Test void laterMaskedOccurrenceDecrementsExistingValue() throws IOException {
        var stats = project(3,2,Map.of("AAA",7L),">ref\nAAAr\n",">hap\nTTT\n");
        assertEquals(1,stats.maskedWindows());
        var rows = Files.readAllLines(output());
        assertEquals("reference\tref\t1\tAAA\t7\t0\t2\t5\ttrue",rows.get(2));
        assertEquals("haplotype\thap\t0\tAAA\t7\t7\t2\t5\tfalse",rows.get(3));
    }

    @Test void underflowCountsDistinctKeysAndClampsAtZero() throws IOException {
        var stats = project(3,2,Map.of("CCC",2L),">ref\nAAAAACCCCC\n",null);
        assertEquals(new JellyfishLocus.Stats(8,0,5,0,0,2),stats);
        var rows = Files.readAllLines(output());
        assertEquals("reference\tref\t0\tAAA\t0\t1\t3\t0\tfalse",rows.get(1));
        assertEquals("reference\tref\t7\tCCC\t2\t2\t3\t0\tfalse",rows.get(8));
    }

    @Test void ambiguousLocusSuppressesUpstreamUnderflowDiagnostic() throws IOException {
        var stats = project(3,2,Map.of("CCC",1L),">ref\nCCCCCNAAA\n",null);
        assertEquals(3,stats.maskedWindows());
        assertEquals(0,stats.inconsistentKeys());
        assertEquals("reference\tref\t0\tCCC\t1\t1\t3\t0\tfalse",Files.readAllLines(output()).get(1));
    }

    @Test void shortReferenceAndHaplotypeHaveNoWindows() throws IOException {
        var stats = project(3,2,Map.of("AAA",1L),">ref\nAC\n",">hap\nG\n");
        assertEquals(new JellyfishLocus.Stats(0,0,0,0,1,0),stats);
        assertEquals(1,Files.readAllLines(output()).size());
    }

    @Test void multipleReferenceRecordsRejected() {
        assertThrows(IOException.class, () -> project(3,2,Map.of("AAA",1L),">a\nAAA\n>b\nTTT\n",null));
        assertFalse(Files.exists(output()));
    }

    @ParameterizedTest
    @ValueSource(strings={"N","R","y"})
    void ambiguousHaplotypesAreRejectedEvenIfShort(String ambiguity) {
        assertThrows(IOException.class, () -> project(3,2,Map.of("AAA",1L),">ref\nAAA\n",">h\n"+ambiguity+"\n"));
        assertFalse(Files.exists(output()));
    }

    @Test void evenKIsNotValidForLocityper() {
        assertThrows(IOException.class, () -> project(4,2,Map.of("AAAA",1L),">ref\nAAAA\n",null));
        assertFalse(Files.exists(output()));
    }

    @Test void preexistingOutputSurvives() throws IOException {
        Files.writeString(output(),"previous");
        assertThrows(IOException.class, () -> project(3,2,Map.of("AAA",1L),">ref\nAAA\n",null));
        assertEquals("previous",Files.readString(output()));
    }

    private static String canonical(String s) {
        StringBuilder rc = new StringBuilder();
        for (int i=s.length()-1; i>=0; i--) rc.append("TGCA".charAt("ACGT".indexOf(s.charAt(i))));
        String reverse = rc.toString();
        return s.compareTo(reverse)<0 ? s : reverse;
    }

    @ParameterizedTest
    @ValueSource(ints={1,7,25,31})
    void growingLocusMapMatchesLiteralWindowEnumeration(int k) throws IOException {
        var rng = new Random(42);
        StringBuilder source = new StringBuilder();
        for (int i=0; i<1500; i++) source.append("ACGT".charAt(rng.nextInt(4)));
        String ref = source.append(source.substring(100,440)).toString();
        int n = ref.length()-k+1;
        Map<String,Long> local = new TreeMap<>(), genome = new TreeMap<>();
        for (int i=0; i<n; i++) local.merge(canonical(ref.substring(i,i+k)),1L,Long::sum);
        local.forEach((key,count) -> genome.put(key,count+3));
        var stats = project(k,2,genome,">r\n"+ref+"\n",null);
        assertEquals(new JellyfishLocus.Stats(n,0,0,0,0,0),stats);
        var rows = Files.readAllLines(output());
        for (int i=0; i<n; i++) {
            String key = canonical(ref.substring(i,i+k));
            long count = genome.get(key);
            assertEquals("reference\tr\t"+i+"\t"+key+"\t"+count+"\t"+count+"\t"+local.get(key)
                    +"\t3\tfalse",rows.get(i+1));
        }
    }
}

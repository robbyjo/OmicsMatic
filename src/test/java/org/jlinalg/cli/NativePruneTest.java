/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class NativePruneTest {
    @TempDir Path root;
    private String log;
    private static final String RESOURCE="/org/jlinalg/genetics/plink-pruning/";

    private List<String> resource(String name) throws Exception {
        try (var in=getClass().getResourceAsStream(RESOURCE+name)) {
            return new String(Objects.requireNonNull(in).readAllBytes(),java.nio.charset.StandardCharsets.UTF_8)
                    .lines().toList();
        }
    }

    private int run(String name,String unit,int size,String... args) {
        var cmd=new ArrayList<>(List.of("--task","prune","--engine","native","--bfile",
                root.resolve("panel").toString(),"--r2","0.2","--window-unit",unit,
                "--window-size",String.valueOf(size),"--out",root.resolve(name).toString()));
        Collections.addAll(cmd,args);
        var bytes=new ByteArrayOutputStream();
        var stream=new PrintStream(bytes);
        int rc=PlinkToolsCli.run(cmd.toArray(String[]::new),stream,stream);
        log=bytes.toString();
        return rc;
    }

    private List<String> list(String file) throws IOException {
        return Files.readAllLines(root.resolve(file));
    }

    @Test void matchesFourRecordedPlink2Partitions() throws Exception {
        for (String ext:List.of("bed","bim","fam")) {
            try (var in=getClass().getResourceAsStream(RESOURCE+"known."+ext)) {
                Files.copy(Objects.requireNonNull(in),root.resolve("panel."+ext));
            }
        }
        var keep=root.resolve("keep.txt");
        Files.write(keep,resource("samples.tsv").stream().map(l->l.split("\t"))
                .filter(f->f[2].equals("yes")).map(f->f[0]+" "+f[1]).toList());
        for (String order:List.of("legacy","backward")) {
            for (boolean kb:List.of(false,true)) {
                String label="plink2-"+(kb ? "kb" : "count")+"-"+order;
                assertEquals(0,run(label,kb ? "kb" : "variants",kb ? 50 : 20,"--step-size",
                        kb ? "1" : "5","--pair-order",order,"--keep",keep.toString()),log);
                for (String suffix:List.of("in","out"))
                    assertEquals(resource(label+"."+suffix),list(label+"/prune."+suffix));
            }
        }
    }

    private void panel(int[] positions, int... counts) throws IOException {
        var fam=new ArrayList<String>();
        for (int i=0;i<60;i++) fam.add("F I"+i+" 0 0 1 -9");
        Files.write(root.resolve("panel.fam"),fam);
        var bim=new ArrayList<String>();
        try (var bed=Files.newOutputStream(root.resolve("panel.bed"))) {
            bed.write(new byte[]{0x6c,0x1b,1});
            for (int j=0;j<counts.length;j++) {
                bim.add("1 V"+j+" 0 "+positions[j]+" A G");
                for (int block=0;block<15;block++) {
                    int packed=0;
                    for (int k=0;k<4;k++) {
                        int call=switch(counts[j]) {
                            case -1 -> 1; // missing
                            case -2 -> 2; // heterozygous
                            default -> 4*block+k<counts[j] ? 0 : 3;
                        };
                        packed |= call<<(2*k);
                    }
                    bed.write(packed);
                }
            }
        }
        Files.write(root.resolve("panel.bim"),bim);
    }

    @Test void pairOrderCanChangeRetainedSetAndDropAnIntermediateWinner() throws Exception {
        panel(new int[]{1,2,3},30,16,6);
        assertEquals(0,run("forward","kb",250,"--pair-order","legacy"),log);
        assertEquals(List.of("V0","V2"),list("forward/prune.in"));
        assertEquals(0,run("reverse","kb",250),log);
        assertTrue(log.contains("backward"));
        assertEquals(List.of("V0"),list("reverse/prune.in"));
        panel(new int[]{1,2,3},6,16,30);
        assertEquals(0,run("cascade","kb",250),log);
        assertEquals(List.of("V2"),list("cascade/prune.in"));
        var rows=list("cascade/decisions.tsv");
        assertTrue(rows.get(1).contains("DROP_LD\tV1\t60\t"));
        assertTrue(rows.get(2).contains("DROP_LD\tV2\t60\t"));
    }

    @Test void includesWindowEndpointButPreservesExactRSquaredBoundary() throws Exception {
        panel(new int[]{1,250001,250002,1000000,1000001},30,30,30,30,10);
        assertEquals(0,run("edge","kb",250),log);
        assertEquals(List.of("V0","V2","V3","V4"),list("edge/prune.in"));
        assertEquals(List.of("V1"),list("edge/prune.out"));
    }

    @Test void extractsInBimOrderBeforeCountingWindowPositions() throws Exception {
        panel(new int[]{1,2,3,4},30,6,30,6);
        var ids=root.resolve("ids");
        Files.writeString(ids,"V2\nV0\n");
        assertEquals(0,run("selected","variants",2,"--extract",ids.toString()),log);
        assertEquals(List.of("V0"),list("selected/prune.in"));
        assertEquals(List.of("V2"),list("selected/prune.out"));
        Files.writeString(ids,"V0\nmissing\n");
        assertEquals(2,run("unknown","kb",1,"--extract",ids.toString()),log);
        assertFalse(Files.exists(root.resolve("unknown/prune.in")));
    }

    @Test void isolatedAndNonvariableCallsHaveDifferentOutcomes() throws Exception {
        panel(new int[]{5,8,9,500000},-1,-2,0,-1);
        assertEquals(0,run("mixed","kb",250),log);
        assertEquals(List.of("V3"),list("mixed/prune.in"));
        var rows=list("mixed/decisions.tsv");
        assertTrue(rows.get(1).contains("DROP_UNOBSERVED"));
        assertTrue(rows.get(2).contains("DROP_CONSTANT"));
        assertTrue(rows.get(4).contains("KEEP_ISOLATED"));
        assertTrue(log.contains("NO PAIRS TESTED"));
        assertEquals(0,run("empty","variants",4),log);
        assertTrue(list("empty/prune.in").isEmpty());
        assertTrue(log.contains("NO RETAINED MARKERS"));
    }

    @Test void rejectsIncompatibleUnitsAndSmallFounderSets() throws Exception {
        panel(new int[]{1,2},6,16);
        assertEquals(2,run("step","kb",1000,"--step-size","10"),log);
        assertEquals(2,run("physical","kb",1000,"--step-size","100kb"),log);
        assertEquals(2,run("order","kb",250,"--pair-order","auto"),log);
        assertEquals(2,run("bounds","variants",2,"--step-size","3"),log);
        var keep=root.resolve("keep");
        Files.write(keep,list("panel.fam").subList(0,49).stream()
                .map(line->"F "+line.split(" ")[1]).toList());
        assertEquals(2,run("few","kb",250,"--keep",keep.toString()),log);
        assertTrue(log.contains("50 selected founders"));
        for (String name:List.of("step","physical","order","bounds","few")) {
            assertFalse(Files.exists(root.resolve(name+"/prune.in")));
            assertFalse(Files.exists(root.resolve(name+"/decisions.tsv")));
            assertTrue(Files.exists(root.resolve(name+"/WARNINGS.md")));
        }
    }

    @Test void missingPanelSkipsBeforeWritingLists() {
        assertEquals(3,run("skip","kb",250),log);
        assertTrue(log.contains("SKIP3"));
        assertFalse(Files.exists(root.resolve("skip/prune.out")));
        assertTrue(Files.exists(root.resolve("skip/WARNINGS.md")));
    }
}

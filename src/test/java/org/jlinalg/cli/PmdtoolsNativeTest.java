/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PmdtoolsNativeTest {
    @TempDir Path temp;
    private static final String HEADER="@SQ\tSN:chr1\tLN:200000";
    private static String line(String name,int flag,String cigar,String read,String qual,String md) {
        return name+"\t"+flag+"\tchr1\t100\t60\t"+cigar+"\t*\t0\t0\t"+read+"\t"+qual+(md==null?"":"\tMD:Z:"+md);
    }
    private Path input(String... records) throws IOException {
        Path path=Files.createTempFile(temp,"input-",".sam");
        List<String> lines=new ArrayList<>(List.of(HEADER));
        lines.addAll(Arrays.asList(records));Files.write(path,lines);
        return path;
    }
    private Path run(String op,Path file,String... extra) throws Exception {
        Map<String,String> options=new HashMap<>();
        options.put("input",file.toString());
        for (int i=0;i<extra.length;i+=2) options.put(extra[i],extra[i+1]);
        Path dir=Files.createTempDirectory(temp,"pmd-");
        PmdtoolsNative.run(op,options,dir,new LinkedHashMap<>(),new ArrayList<>());
        return dir;
    }

    @Test void doubleAndSingleCustomTerminiUseDistinctThreePrimeBasesAndInclusiveQuality() throws Exception {
        String left=line("left",0,"6M","TAAAAA","!IIIII","0C5");
        String rightDouble=line("double",0,"6M","AAAAAA","IIIIII","5G0");
        String rightSingle=line("single",0,"6M","AAAAAT","IIIIII","5C0");
        String noHit=line("none",0,"6M","AAAAAA","IIIIII","6");
        Path f=input(left,rightDouble,rightSingle,noHit);
        assertEquals(List.of(HEADER,left,rightDouble),Files.readAllLines(run("terminal",f).resolve("filtered.sam")));
        assertEquals(List.of(HEADER,left,rightSingle),Files.readAllLines(run("terminal",f,"library","single").resolve("filtered.sam")));
        assertEquals(List.of(HEADER,rightDouble),Files.readAllLines(run("terminal",f,"min-baseq","1").resolve("filtered.sam")));
    }

    @Test void reverseOrientationAndQualityCoordinatesFollowTheMolecularRead() throws Exception {
        String low=line("low",16,"5M","AAATA","IIII!","4G0");
        String high=line("high",16,"5M","AAATA","!IIII","4G0");
        Path d=run("terminal",input(low,high),"positions","0","library","single","min-baseq","20");
        assertEquals(List.of(HEADER,high),Files.readAllLines(d.resolve("filtered.sam")));
    }

    @Test void preservesOriginalHandlingOfClipsInsertionsAndDeletions() throws Exception {
        assertEquals("-CAAA",PmdtoolsNativeAlignment.orient("ATAAA","IIIII","0C3","1S4M",false).reference());
        assertEquals("A-CAA",PmdtoolsNativeAlignment.orient("ACTAA","IIIII","1C2","1M1I3M",false).reference());
        assertEquals("ACAA",PmdtoolsNativeAlignment.orient("ATAA","IIII","1^G0C2","1M1D3M",false).reference());
        // A D before an I moves the release script's gap cursor and keeps the deleted base in the MD skeleton.
        assertEquals("AGC-T",PmdtoolsNativeAlignment.orient("ATCGT","IIIII","1^G0C2","1M1D1M1I2M",false).reference());
    }

    @Test void exactTaggedPythonLikelihoodsCoverBothLibrariesAndContextBranches() throws Exception {
        var a=PmdtoolsNativeAlignment.orient("TACGCA","I9DI5=","0C4G0","6M",false);
        var unmodified=PmdtoolsNativeModel.score(a,false,0,PmdtoolsNativeModel.Context.ALL,false);
        assertEquals(.06262737895728095,unmodified.damaged(),2e-15);
        assertEquals(5.083297135796469e-6,unmodified.modern(),2e-18);
        assertEquals(9.418997731474443,unmodified.logRatio(),2e-13);
        assertEquals(8.912302031492226,PmdtoolsNativeModel.score(a,true,0,PmdtoolsNativeModel.Context.ALL,false).logRatio(),2e-13);
        assertEquals(4.389280446413177,PmdtoolsNativeModel.score(a,false,0,PmdtoolsNativeModel.Context.CPG,false).logRatio(),2e-13);
        assertEquals(4.775654393986656,PmdtoolsNativeModel.score(a,false,0,PmdtoolsNativeModel.Context.EXCLUDE_CPG,false).logRatio(),2e-13);
        assertEquals(9.418997731474443,PmdtoolsNativeModel.score(a,false,0,PmdtoolsNativeModel.Context.UDG_HALF,false).logRatio(),2e-13);
    }

    @Test void scoreBoundsAreInclusiveBelowExclusiveAboveAndDoNotHideUnretainedScores() throws Exception {
        String noEvidence=line("noSites",0,"5M","AAAAA","IIIII","5");
        String damage=line("damage",0,"5M","TAAAA","IIIII","0C4");
        Path f=input(noEvidence,damage);
        assertEquals(List.of(HEADER,noEvidence,damage),Files.readAllLines(run("score",f,"minimum-score","0").resolve("filtered.sam")));
        Path less=run("score",f,"maximum-score","0");
        assertEquals(List.of(HEADER),Files.readAllLines(less.resolve("filtered.sam")));
        assertEquals(3,Files.readAllLines(less.resolve("scores.tsv")).size());
        assertEquals(List.of(HEADER),Files.readAllLines(run("score",f,"minimum-score","-20000").resolve("filtered.sam")));
    }

    @Test void missingMdShortQualityAndUnsupportedCigarAreExcludedAndExistingDsIsExplicit() throws Exception {
        String tagged=line("tag",0,"5M","TAAAA","IIIII","0C4")+"\tDS:Z:-123";
        Path f=input(line("noMd",0,"5M","AAAAA","IIIII",null),
                line("short",0,"1M","T","I","0C0"),line("skip",0,"2M1N3M","AAAAA","IIIII","5"),
                line("missingQ",0,"5M","AAAAA","*","5"),tagged);
        assertThrows(IOException.class,()->run("score",f));
        Path out=run("score",f,"existing-score","recompute","minimum-score","0");
        var lines=Files.readAllLines(out.resolve("filtered.sam"));
        assertEquals(2,lines.size());
        assertFalse(lines.get(1).endsWith("-123"));
        assertTrue(lines.get(1).matches(".*\\tDS:Z:[0-9.]+"));
        assertEquals(2,Files.readAllLines(out.resolve("scores.tsv")).size());
    }

    @Test void recomputingParsesTheExistingScoreLikeThePythonRelease() throws Exception {
        String record=line("tag",0,"5M","TAAAA","IIIII","0C4");
        for (String tag : List.of("invalid","0x1.0p2","2.0f","")) {
            Path f=input(record+"\tDS:Z:"+tag);
            assertTrue(assertThrows(IOException.class,()->run("score",f,"existing-score","recompute")).getMessage().contains("nonnumeric"));
        }
        for (String tag : List.of("+1.2e-3","-Infinity","NaN","1_000.25")) {
            Path f=input(record+"\tDS:Z:"+tag);
            assertEquals(2,Files.readAllLines(run("score",f,"existing-score","recompute").resolve("scores.tsv")).size());
        }
    }

    @Test void outOfRangeTerminalOffsetsAndMalformedMdHaveActionableErrors() throws Exception {
        Path f=input(line("short",0,"3M","TAA","III","0C2"));
        assertTrue(assertThrows(IOException.class,()->run("terminal",f,"positions","0,3")).getMessage().contains("index"));
        assertTrue(assertThrows(IOException.class,()->run("terminal",f,"positions","-4")).getMessage().contains("index"));
        Path bad=input(line("bad",0,"4M","TAAA","IIII","999999999"));
        assertTrue(assertThrows(IOException.class,()->run("score",bad)).getMessage().contains("reconstruct"));
        Path mixed=input(line("badGap",0,"2M50D1I2M","TAAAA","IIIII","20"));
        assertTrue(assertThrows(IOException.class,()->run("score",mixed)).getMessage().contains("MD match length"));
    }
}

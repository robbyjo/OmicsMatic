/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ArtmsNativeTest {
    @TempDir Path temp;
    private static final String EV="Raw file\tProteins\tLeading razor protein\tModified sequence\tCharge\tIntensity\tMS/MS count\tModifications";
    private static final String KEY="RawFile\tIsotopeLabelType\tCondition\tBioReplicate\tRun";
    private static final String HEADER="ProteinName\tPeptideSequence\tPrecursorCharge\tFragmentIon\tProductCharge\tIsotopeLabelType\tCondition\tBioReplicate\tRun\tFraction\tIntensity";

    private Path input(String name,String... lines) throws IOException {
        Path file=temp.resolve(name);
        Files.write(file,List.of(lines));
        return file;
    }
    private List<String> invoke(String op,Path evidence,Path keys,String... extra) throws Exception {
        Map<String,String> opts=new HashMap<>(Map.of("evidence",evidence.toString(),"keys",keys.toString()));
        for (int i=0;i<extra.length;i+=2) opts.put(extra[i],extra[i+1]);
        Path dir=Files.createTempDirectory(temp,"result-");
        ArtmsNative.run(op,opts,dir,new LinkedHashMap<>(),new ArrayList<>());
        return Files.readAllLines(dir.resolve(op.equals("prepare")?"msstats-input.tsv":"spectral-counts.tsv"));
    }

    @Test void sortedJoinThenFirstSeenPivotCompletesMissingCellsAndUsesLeadingAccessions() throws Exception {
        Path keys=input("keys",KEY,"rB\tL\tB\t2\t2","rA\tL\tA\t1\t1");
        Path e=input("ev",EV,
                "rB\tp2\ttr|T2|second\t_Y_\t3\t19\t1\tunmodified",
                "rA\tp1;p3\tsp|T1|first\t_X_\t2\t4\t1\tunmodified",
                "rA\tp1;p3\tsp|T1|first\t_X_\t2\t8\t2\tunmodified",
                "rB\tCON__trash\tT1\t_Z_\t3\t400\t1\tunmodified",
                "rA\t\tT1\t_Z_\t3\t2\t1\tunmodified");
        assertEquals(List.of(HEADER,
                "T1\tX\t2\tNA\tNA\tL\tA\t1\t1\t1\t12",
                "T1\tX\t2\tNA\tNA\tL\tB\t2\t2\t1\tNA",
                "T2\tY\t3\tNA\tNA\tL\tA\t1\t1\t1\tNA",
                "T2\tY\t3\tNA\tNA\tL\tB\t2\t2\t1\t19"),invoke("prepare",e,keys));
    }

    @Test void fractionsKeysTakePrecedenceAndMissingValuesPropagateWithinDuplicateSum() throws Exception {
        Path keys=input("keys",KEY+"\tFractionKey","r1\tL\tA\t1\t1\t4","r2\tL\tA\t1\t1\t9");
        Path e=input("ev",EV+"\tFraction",
                "r1\tP\tP\t_A_\t2\t0.8\t1\tPhospho\t200",
                "r1\tP\tP\t_A_\t2\t10\t1\tPhospho\t200",
                "r2\tP\tP\t_A_\t2\t1\t1\tPhospho\t200",
                "r2\tQ\tQ\t_B_\t2\t1000\t1\tUnmodified\t200");
        assertEquals(List.of(HEADER,"P\tA\t2\tNA\tNA\tL\tA\t1\t1\t4\tNA",
                "P\tA\t2\tNA\tNA\tL\tA\t1\t1\t9\t1"),
                invoke("prepare",e,keys,"modification","PH"));
    }

    @Test void acceptsIsotopeKeysContrastSubsetsAndMaxQuantGroups() throws Exception {
        Path keys=input("keys",KEY,"r1\tH\tHeavy\ta\t1","r1\tL\tLight\tb\t2","r2\tL\tSpare\tc\t3");
        Path e=input("ev",EV+"\tIsotopeLabelType",
                "r1\tP;Q\tP\t_X_\t2\t4\t1\tnone\tL",
                "r1\tP;Q\tP\t_X_\t2\t9\t2\tnone\tH",
                "r2\tP;Q\tP\t_X_\t2\t14\t1\tnone\tL");
        Path contrast=input("c","Heavy-Light");
        var rows=invoke("prepare",e,keys,"protein-groups","keep","contrasts",contrast.toString());
        assertEquals(5,rows.size());
        assertTrue(rows.get(1).startsWith("P;Q\tX\t2\tNA\tNA\tH\tHeavy\ta\t1\t1\t9"));
        assertTrue(rows.get(4).endsWith("\tLight\tb\t2\t1\t4"));
        assertTrue(rows.stream().noneMatch(line -> line.contains("Spare")));
    }

    @Test void disablingFiltersKeepsContaminantsAndRequiresNoRazorColumn() throws Exception {
        Path keys=input("keys",KEY,"r1\tL\tA\t1\t1");
        Path e=input("ev","Raw.file\tProteins\tModified.sequence\tCharge\tIntensity\tFraction",
                "r1\tREV__P\t_A_B_\t2\t5\t10");
        assertEquals(List.of(HEADER,"REV__P\tAB\t2\tNA\tNA\tL\tA\t1\t1\t10\t5"),
                invoke("prepare",e,keys,"filters","false"));
    }

    @Test void exportedSpectralCountsUseRawFileOnlyAndRetainContaminants() throws Exception {
        Path keys=input("keys",KEY+"\tFraction","r1\tH\tHeavy\t1\t2\t1","r1\tL\tLight\t2\t10\t2");
        Path e=input("ev","RawFile\tProteins\tMS.MS.count\tIntensity",
                "r1\tREV__P\t3\t0","r1\tREV__P\t4\tNA","r1\tQ\tNA\t5");
        assertEquals(List.of("AllCondition\tProteins\tspectral_counts","Heavy_1_2\tREV__P\t7",
                "Light_2_10\tREV__P\t7"),invoke("spectral-counts",e,keys));
    }

    @Test void preservesSmallDuplicateSignalsAndRejectsNonrepresentableIdentifiers() throws Exception {
        Path keys=input("keys",KEY,"a\tL\tA\tb\t1");
        Path e=input("ev",EV,"a\tP\tP\t_X_\t2\t10000000000000000\t1\tNone",
                "a\tP\tP\t_X_\t2\t1\t1\tNone","a\tP\tP\t_X_\t2\t1\t1\tNone");
        var rows=invoke("prepare",e,keys);
        assertEquals(10000000000000002d,Double.parseDouble(rows.get(1).split("\\t")[10]));
        Path bad=input("bad",EV,"a\tQ\t\"bad\tID\"\t_X_\t2\t4\t1\tNone");
        assertThrows(IOException.class,()->invoke("prepare",bad,keys));
    }

    @Test void rejectsUnknownContrastAllMissingIntensityAndAmbiguousDesign() throws Exception {
        Path keys=input("keys",KEY,"r1\tL\tA\t1\t1");
        Path e=input("ev",EV,"r1\tP\tP\t_A_\t2\tNA\t1\tnone");
        Path contrast=input("c","A-B");
        assertThrows(IOException.class,()->invoke("prepare",e,keys,"contrasts",contrast.toString()));
        assertThrows(IOException.class,()->invoke("prepare",e,keys));
        Path bad=input("bad",KEY,"r1\tL\tA___B\t1\t2");
        assertThrows(IOException.class,()->invoke("prepare",e,bad));
    }
}

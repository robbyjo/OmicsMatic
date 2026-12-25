/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantPrecisionTest {
    @TempDir Path dir;
    static final String HIGH="16\t16\t32\t16\t64\t16\t128\t16\t16\t16";
    static final String LOW="16\t16\t8\t16\t4\t16\t2\t16\t16\t16";
    static final String MID="16\t16\t16\t16\t16\t16\t16\t16\t16\t16";
    static String group(int id,String values) {
        return id+"\tP"+id+"\t\t\t\t1\t2\t"+values+"\n";
    }
    static final String TABLE=group(7,HIGH)+group(8,MID)+group(12,LOW);

    Path check(int expected,String rows,String... options) throws Exception {
        Path base=Files.createTempDirectory(dir,"run-");
        Path out=base.resolve("out"), input=base.resolve("groups.tsv");
        String header="id\tProtein IDs\tReverse\tPotential contaminant\tOnly identified by site\tUnique peptides\tRazor + unique peptides";
        for (int i=1;i<=10;i++) header+="\tReporter intensity corrected "+i;
        if (rows!=null) Files.writeString(input,header+"\n"+rows);
        var args=new ArrayList<>(List.of("precision","--groups",input.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var messages=new ByteArrayOutputStream();
        try (var p=new PrintStream(messages)) {
            assertEquals(expected,MaxQuantTmtCli.run(args.toArray(String[]::new),p,p),messages::toString);
        }
        String warnings=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains(expected==3?"SKIP3":expected==2?"FAIL2":"Licensed search skipped"));
        assertFalse(Files.exists(out.resolve("run")));
        if (expected!=0) assertFalse(Files.exists(out.resolve("precision.tsv")));
        return out;
    }

    @Test void keepsTenChannelMembershipAndReportsTheNominalEffect() throws Exception {
        String extra=group(20,HIGH.replaceFirst("16","0"))+group(21,HIGH).replace("P21\t","P21\t+")
                +group(22,HIGH).replace("\t1\t2\t","\t0\t2\t");
        Path out=check(0,TABLE+extra);
        var totals=Files.readAllLines(out.resolve("summary.tsv"));
        assertTrue(totals.containsAll(List.of("export_rows\t6","eligible\t4","complete\t3","zero_reporters\t1")));
        var rows=Files.readAllLines(out.resolve("precision.tsv"));
        assertEquals(4,rows.size());
        var values=rows.get(1).split("\t");
        assertEquals("7",values[0]);
        assertEquals(2,Double.parseDouble(values[2]),1e-12);
        assertEquals(Math.sqrt(1.0/3),Double.parseDouble(values[5]),1e-12);
        assertEquals(1-9*Math.sqrt(3)/16,Double.parseDouble(values[8]),1e-12);
        assertTrue(Double.parseDouble(values[1])<2 && Double.parseDouble(values[3])>2);
        assertEquals(16,Files.readAllLines(out.resolve("arithmetic.tsv")).size());
        assertEquals(31,Files.readAllLines(out.resolve("medians.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Possible zero SE"));
    }

    @Test void explicitReversalNegatesEffectsAndPreservesUnadjustedP() throws Exception {
        Path a=check(0,TABLE);
        Path b=check(0,TABLE,"--channels","2,4,6,3,5,7","--digits","6","--permutations","21","--t-seed","13");
        var x=Files.readAllLines(a.resolve("precision.tsv")).get(1).split("\t");
        var y=Files.readAllLines(b.resolve("precision.tsv")).get(1).split("\t");
        assertEquals(-Double.parseDouble(x[2]),Double.parseDouble(y[2]),1e-14);
        assertEquals(x[8],y[8]);
        assertTrue(Double.parseDouble(y[3])-Double.parseDouble(y[1]) < Double.parseDouble(x[3])-Double.parseDouble(x[1]));
    }

    @Test void checksAllTokensEvenWhenFiltered() throws Exception {
        for (var token:List.of("NA","-1","1e-999","1.00001","NaN","Infinity",""))
            check(2,TABLE+group(13,HIGH.replaceFirst("16",token)).replace("P13\t","P13\t+"));
        check(2,TABLE+group(8,HIGH));
    }
    @Test void invalidSettingsFail() throws Exception {
        for (String channels:List.of("3,5,5,2,4,6","3,5,7,2,4,0","1,2,3","7,8,9,10,11,12"))
            check(2,TABLE,"--channels",channels);
        check(2,TABLE,"--digits","0");
        check(2,TABLE,"--permutations","0");
    }
    @Test void emptyPanelIsExplicit() throws Exception {
        var out=check(0,group(6,MID.replaceFirst("16","0")));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertFalse(Files.exists(out.resolve("precision.tsv")));
    }
    @Test void unavailableFileSkipsWithoutFallback() throws Exception { check(3,null); }
}

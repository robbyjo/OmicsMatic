/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantEffectsTest {
    @TempDir Path dir;
    private Path groups, profiles, design, unique, razor, output;
    private static final String PLAN = "channel\tgroup\n3\tgroup33\n5\tgroup33\n7\tgroup33\n"
            + "2\tcontrol\n4\tcontrol\n6\tcontrol\n8\tgroup10\n9\tgroup10\n10\tgroup10\n";
    private static final String LIST = "profile\tpolicy\tfile\nunique_only\tunique\tunique.tsv\n"
            + "with_razor\trazor\trazor.tsv\n";
    private static final String LOW = "1\t1\t1\t1\t1\t1\t1\t1\t1\t1";
    private static final String MID = "2\t2\t2\t2\t2\t2\t2\t2\t2\t2";
    // After log2 centering on MID, the nine design values are 1,2,3 then 4,5,6 then 7,8,9.
    private static final String HIGH = "64\t32\t4\t64\t8\t128\t16\t256\t512\t1024";
    private static final String SWAPPED = "64\t4\t32\t8\t64\t16\t128\t256\t512\t1024";

    private static String header(boolean reconstructed) {
        var h = new StringBuilder("id\tProtein IDs\tReverse\tPotential contaminant\tOnly identified by site"
                + "\tUnique peptides\tRazor + unique peptides");
        if (reconstructed) h.append("\tSelected peptides");
        for (int c=1; c<=10; c++) h.append("\tReporter intensity corrected ").append(c);
        return h.append('\n').toString();
    }

    private static String group(int id, String values, int selected) {
        return id + "\tP" + id + "\t\t\t\t1\t2" + (selected < 0 ? "" : "\t" + selected) + "\t" + values + "\n";
    }

    private void tables(String last, String uniqueLast, String razorLast) throws IOException {
        Files.writeString(groups, header(false) + group(11,LOW,-1) + group(22,MID,-1) + group(77,last,-1));
        Files.writeString(unique, header(true) + group(77,uniqueLast,1) + group(11,LOW,1) + group(22,MID,1));
        Files.writeString(razor, header(true) + group(22,MID,2) + group(77,razorLast,2) + group(11,LOW,2));
    }

    @BeforeEach void setup() throws IOException {
        Path nested = Files.createDirectory(dir.resolve("reconstructed"));
        groups = dir.resolve("proteinGroups.txt");
        profiles = Files.writeString(nested.resolve("profiles.tsv"), LIST);
        design = Files.writeString(dir.resolve("design.tsv"), PLAN);
        unique = nested.resolve("unique.tsv");
        razor = nested.resolve("razor.tsv");
        output = dir.resolve("out");
        tables(HIGH,HIGH,SWAPPED);
    }

    private void run(int code, String... extra) throws IOException {
        var args = new ArrayList<>(List.of("effects","--groups",groups.toString(),"--profiles",profiles.toString(),
                "--design",design.toString(),"--out",output.toString()));
        args.addAll(List.of(extra));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages,true,StandardCharsets.UTF_8)) {
            assertEquals(code,MaxQuantTmtCli.run(args.toArray(String[]::new),stream,stream),messages::toString);
        }
        assertFalse(Files.exists(output.resolve("run")));
        if (code != 0) {
            String signal = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(messages.toString().contains(signal),messages::toString);
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(signal));
            try (var paths = Files.list(output)) {
                assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                        paths.map(p -> p.getFileName().toString()).sorted().toList());
            }
        }
    }

    private List<Map<String,String>> rows(String file) throws IOException {
        List<String> lines = Files.readAllLines(output.resolve(file));
        String[] header = lines.get(0).split("\t",-1);
        var rows = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1,lines.size())) {
            String[] cells = line.split("\t",-1);
            assertEquals(header.length,cells.length,line);
            var data = new HashMap<String,String>();
            for (int i=0; i<header.length; i++) assertNull(data.put(header[i],cells[i]));
            rows.add(data);
        }
        return rows;
    }

    private Map<String,String> row(String file, String profile, int id, String panel) throws IOException {
        var hits = rows(file).stream().filter(r -> profile.equals(r.get("profile"))
                && Integer.toString(id).equals(r.get("id")) && (panel == null || panel.equals(r.get("panel")))).toList();
        assertEquals(1,hits.size(),file+" "+profile+" "+id+" "+panel);
        return hits.get(0);
    }

    @Test void centeredEffectsUseDesignOrderAndMatchReorderedProfilesById() throws IOException {
        run(0);
        assertEquals(18,rows("selections.tsv").size());
        assertFalse(rows("comparison.tsv").isEmpty());
        assertFalse(rows("summary.tsv").isEmpty());
        assertFalse(rows("medians.tsv").isEmpty());
        for (String panel : List.of("own","common")) {
            for (String name : List.of("published","unique_only","with_razor")) {
                var high = row("selections.tsv",name,77,panel);
                assertEquals("P77",high.get("protein_ids"));
                assertEquals(name.equals("with_razor") ? 3 : -3,Double.parseDouble(high.get("difference")),1e-10);
                assertEquals(0.0213116411287569,Double.parseDouble(high.get("t_p")),1e-10);
                assertEquals(0.001,Double.parseDouble(high.get("anova_p")),1e-10);
                var low = row("selections.tsv",name,11,panel);
                for (String test : List.of("t","anova")) {
                    assertEquals(0,Double.parseDouble(high.get(test+"_q")),1e-12);
                    assertEquals("true",high.get(test+"_pass"));
                    assertEquals(1,Double.parseDouble(low.get(test+"_p")),1e-12);
                    assertEquals("false",low.get(test+"_pass"));
                }
            }
        }
    }

    @Test void missingPoolExcludesOnlyFromFullPanelsAndChangesCommonMembership() throws IOException {
        tables(HIGH,"0"+HIGH.substring(HIGH.indexOf('\t')),HIGH);
        run(0,"--permutations","17","--t-seed","7","--anova-seed","0");
        var partial = row("eligibility.tsv","unique_only",77,null);
        assertEquals("true",partial.get("eligible"));
        assertEquals("true",partial.get("complete_group"));
        assertEquals("false",partial.get("complete_panel"));
        assertEquals(14,rows("selections.tsv").size());
        var kept = rows("selections.tsv").stream().filter(r -> "77".equals(r.get("id"))).toList();
        assertEquals(2,kept.size());
        assertTrue(kept.stream().allMatch(r -> r.get("panel").equals("own")));
        assertEquals(Set.of("published","with_razor"),Set.of(kept.get(0).get("profile"),kept.get(1).get("profile")));
    }

    @Test void groupCompletenessRequiresAllReplicatesInOneCondition() throws IOException {
        tables("1\t0\t0\t1\t1\t1\t1\t0\t1\t1","1\t0\t0\t1\t1\t1\t1\t1\t1\t1",HIGH);
        run(0);
        assertEquals("false",row("eligibility.tsv","published",77,null).get("complete_group"));
        assertEquals("true",row("eligibility.tsv","unique_only",77,null).get("complete_group"));
    }

    @Test void flagsAndUniquePeptideFiltersApplyToEveryPolicy() throws IOException {
        for (Path p : List.of(groups,unique,razor)) {
            int selected = p.equals(groups) ? -1 : p.equals(unique) ? 1 : 2;
            var extra = new StringBuilder();
            for (int i=0;i<3;i++) {
                String[] fields = group(80+i,HIGH,selected).split("\t",-1);
                fields[2+i] = "+";
                extra.append(String.join("\t",fields));
            }
            String[] zero = group(83,selected==2 ? HIGH : LOW.replace('1','0'),selected).split("\t",-1);
            zero[5] = "0";
            if (selected == 1) zero[7] = "0";
            extra.append(String.join("\t",zero));
            Files.writeString(p,extra,StandardOpenOption.APPEND);
        }
        run(0);
        assertEquals(18,rows("selections.tsv").size());
        for (String name : List.of("published","unique_only","with_razor")) {
            for (int id=80; id<=83; id++) {
                var r = row("eligibility.tsv",name,id,null);
                for (String column : List.of("eligible","complete_group","complete_panel"))
                    assertEquals("false",r.get(column),name+" "+id+" "+column);
            }
        }
    }

    @Test void noCompletePanelIsExplicit() throws IOException {
        for (Path p : List.of(groups,unique,razor)) {
            int selected = p.equals(groups) ? -1 : p.equals(unique) ? 1 : 2;
            Files.writeString(p,header(selected >= 0)+group(11,"0\t1\t1\t1\t1\t1\t1\t1\t1\t1",selected));
        }
        run(0);
        assertTrue(rows("selections.tsv").isEmpty());
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("NO_RESULT"));
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("NO_RESULT"));
    }

    private void corrupt(int index, String value) throws IOException {
        var lines = Files.readAllLines(razor);
        String[] fields = lines.get(1).split("\t",-1);
        fields[index] = value;
        lines.set(1,String.join("\t",fields));
        Files.write(razor,lines);
        run(2);
    }
    @Test void wrongProteinIdentity() throws IOException { corrupt(1,"OTHER"); }
    @Test void changedFlag() throws IOException { corrupt(3,"+"); }
    @Test void changedPeptideCount() throws IOException { corrupt(5,"2"); }
    @Test void selectedCountMustMatchPolicy() throws IOException { corrupt(7,"1"); }
    @Test void duplicateGroupId() throws IOException { corrupt(0,"77"); }
    @Test void badIntensity() throws IOException { corrupt(9,"-1"); }
    @Test void nonfiniteIntensity() throws IOException { corrupt(10,"Infinity"); }
    @Test void missingGroup() throws IOException {
        Files.writeString(unique,header(true)+group(77,HIGH,1)+group(22,MID,1));
        run(2);
    }
    @Test void unknownPolicy() throws IOException {
        Files.writeString(profiles,LIST.replace("\trazor\t","\tshared\t"));
        run(2);
    }
    @Test void reservedPublishedName() throws IOException {
        Files.writeString(profiles,LIST.replace("with_razor","published"));
        run(2);
    }
    @Test void duplicateChannel() throws IOException {
        Files.writeString(design,PLAN.replace("10\tgroup10","9\tgroup10"));
        run(2);
    }
    @Test void unevenGroups() throws IOException {
        Files.writeString(design,PLAN.replace("7\tgroup33","7\tcontrol"));
        run(2);
    }
    @Test void missingReconstructionSkipsWithoutPartialResults() throws IOException {
        Files.delete(razor);
        run(3);
    }
}

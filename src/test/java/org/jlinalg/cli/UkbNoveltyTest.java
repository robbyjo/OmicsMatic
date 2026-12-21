/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class UkbNoveltyTest {
    @TempDir Path dir;

    private static final String GRAPH="format-version: 1.2\ndata-version: example\n\n"
            +"[Term]\nid: EFO:1\n\n[Term]\nid: EFO:2\nis_a: EFO:1\n\n"
            +"[Term]\nid: EFO:3\nis_a: EFO:2\n\n[Term]\nid: EFO:4\nis_obsolete: true\n";
    private static final String MAPPING="trait\tterm\nT\tEFO:1\nS\tEFO_1\nS\tEFO:2\n";
    private static final String LEADS="trait\tchrom\tpos\tid\nT\t1\t500000\trs0\nS\t1\t500000\trs0\nU\t3\t1\trs3\n";
    private static final String GW="CHR_ID\tCHR_POS\tSNPS\tSTUDY ACCESSION\tP-VALUE\tMAPPED_TRAIT_URI\n"
            +"1\t250000\trs1\tG1\t5E-8\thttp://www.ebi.ac.uk/efo/EFO_3, EFO:3\n"
            +"1\t750001\trs2\tG2\t5E-2000\tEFO:2\n"
            +"1\t749999\trs3\tG3\t5.000001E-8\tEFO:2\n"
            +"1;2\t499999;1\trs4\tG4\t1e-8\tEFO:1\n"
            +"1\t500000\trs5\tG5\t1e-9\tEFO:4\n";
    private static final String OT="chrom\tpos\tid\tstudy\tp\tterm\n"
            +"1\t750000\trs6\tG6\t1.25e-900\tEFO:1\n"
            +"2\t500000\trs7\tG7\t1e-9\tEFO:2\n";

    private String file(String data) throws IOException {
        return Files.writeString(Files.createTempFile(dir,"data",".tsv"),data).toString();
    }

    private Path run(int code,String mode,String input,String... extra) throws Exception {
        Path dest=dir.resolve(UUID.randomUUID().toString());
        var options=new LinkedHashMap<String,String>();
        options.put("--input",file(input));
        if (mode.equals("novelty")) {
            options.put("--efo",file(GRAPH));
            options.put("--mapping",file(MAPPING+"U\tEFO:1\n"));
            options.put("--catalog",file(GW));
            options.put("--opentargets",file(OT));
            options.put("--catalog-release","test-g");
            options.put("--ot-release","test-o");
            options.put("--build","GRCh38");
        }
        for (int i=0;i<extra.length;i+=2) options.put(extra[i],extra[i+1]);
        var args=new ArrayList<>(List.of(mode,"--out",dest.toString()));
        options.forEach((k,v)->{args.add(k);args.add(v);});
        var buf=new ByteArrayOutputStream();
        try (var out=new PrintStream(buf)) {
            assertEquals(code,UkbLociCli.run(args.toArray(String[]::new),out,out),buf::toString);
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) try (var files=Files.list(dest)) {
            assertFalse(files.anyMatch(f->f.toString().endsWith(".tsv")));
        }
        return dest;
    }

    @Test void exactAndChildTermsRespectClosedRadiusAndDoNotDoubleCountPaths() throws Exception {
        Path dest=run(0,"novelty",LEADS);
        var rows=Files.readAllLines(dest.resolve("matches.tsv"));
        assertEquals(5,rows.size());
        assertTrue(rows.get(1).endsWith("\t5E-8\tEFO:3\tEFO:1\t2\t250000"));
        assertTrue(rows.get(2).endsWith("\t5E-8\tEFO:3\tEFO:2\t1\t250000"));
        assertTrue(rows.get(3).endsWith("\t1.25e-900\tEFO:1\tEFO:1\t0\t250000"));
        assertEquals(3,Files.readAllLines(dest.resolve("skipped.tsv")).size());
        assertTrue(Files.readString(dest.resolve("novelty.tsv")).contains("T\t1\t500000\trs0\t1\t1\tREPORTED"));
        assertTrue(Files.readString(dest.resolve("novelty.tsv")).contains("U\t3\t1\trs3\t0\t0\tNO_MATCH_IN_INPUTS"));
    }

    @Test void studyExclusionRemovesBothSources() throws Exception {
        var d=run(0,"novelty",LEADS,"--exclude-studies",file("study\nG1\nG6\n"));
        assertEquals(1,Files.readAllLines(d.resolve("matches.tsv")).size());
        assertEquals(3,Files.readAllLines(d.resolve("novelty.tsv")).stream()
                .filter(s->s.endsWith("\t0\t0\tNO_MATCH_IN_INPUTS")).count());
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("cannot establish novelty"));
    }

    @Test void failWithoutPartialTables() throws Exception {
        run(3,"novelty",LEADS,"--opentargets",dir.resolve("missing").toString());
        run(2,"novelty",LEADS,"--mapping",file(MAPPING));
        run(2,"novelty",LEADS,"--mapping",file(MAPPING+"U\tEFO:4\n"));
        run(2,"novelty",LEADS,"--opentargets",file(OT.replace("1e-9","-1e-9")));
        run(2,"novelty",LEADS,"--build","GRCh37");
        run(2,"novelty",LEADS+"S\t1\t500000\trs0\n");
    }

    @Test void flagsUseAndAndCountReportedSources() throws Exception {
        String s="trait\tchrom\tpos\tid\tgwas_novel\tot_novel\n"
                +"T\t1\t100\ta\t1\t0\nT\t1\t200\tb\t1\t1\nT\t1\t300\tc\t0\t0\n"
                +"S\tX\t1\td\t1\t0\n";
        var dest=run(0,"reported",s);
        assertEquals("0\t2\t1\t1",Files.readAllLines(dest.resolve("summary.tsv")).get(1));
        assertTrue(Files.readAllLines(dest.resolve("reported.tsv")).get(2).endsWith("\t1\t1\t1"));
        run(2,"reported",s+"A\t1\t100\tq\tNA\t1\n");
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SuppaEventsTest {
    @TempDir Path dir;
    private String tx(String gene,String id,String strand,int... pairs) {
        var out=new StringBuilder();
        for(int i=0;i<pairs.length;i+=2) out.append("19\thuman\texon\t").append(pairs[i]).append('\t')
                .append(pairs[i+1]).append("\t.\t").append(strand).append("\t.\tgene_id \"").append(gene)
                .append("\"; transcript_id \"").append(id).append("\";\n");
        return out.toString();
    }
    private int run(Path gtf,String name,String format,String... extra) {
        var args=new ArrayList<>(List.of("generate-events","--gtf",gtf.toString(),"--format",format,
                "--out",dir.resolve(name).toString()));
        args.addAll(List.of(extra));
        var sink=new PrintStream(new ByteArrayOutputStream());
        return SuppaEvents.run(args.toArray(String[]::new),sink,sink);
    }
    private String rows(String name) throws IOException { return Files.readString(dir.resolve(name)); }
    @Test void strictEventsPreserveExonCoordinatesAndReverseStrandLabels() throws IOException {
        String gtf="";
        for(String strand:List.of("+","-")) {
            String g=strand.equals("+")?"F":"R";
            gtf+=tx(g,"one",strand,100,150,200,240,400,450)+tx(g,"two",strand,100,150,300,340,400,450)
                    +tx(g,"skip",strand,100,150,400,450)+tx(g,"short",strand,100,140,400,450)
                    +tx(g,"extended",strand,100,450)+tx(g,"first",strand,5,60,400,450);
        }
        Path file=Files.writeString(dir.resolve("both.gtf"),gtf);
        assertEquals(0,run(file,"strict","ioe"));
        assertTrue(rows("strict/events_MX_strict.ioe").contains("F;MX:19:150-200:240-400:150-300:340-400:+\tone\tone,two"));
        assertTrue(rows("strict/events_SE_strict.ioe").contains("F;SE:19:150-200:240-400:+\tone\tone,skip"));
        assertTrue(rows("strict/events_RI_strict.ioe").contains("F;RI:19:100:150-400:450:+\textended\t"));
        assertTrue(rows("strict/events_A5_strict.ioe").contains("F;A5:19:150-400:140-400:+"));
        assertTrue(rows("strict/events_A3_strict.ioe").contains("R;A3:19:150-400:140-400:-"));
        assertTrue(rows("strict/events_AF_strict.ioe").contains("F;AF:19:5:60-400:100:150-400:+"));
        assertTrue(rows("strict/events_AL_strict.ioe").contains("R;AL:19:5:60-400:100:150-400:-"));
        assertTrue(rows("strict/events_SE_strict.gtf").contains("19\tboth.gtf\texon\t200\t240\t.\t-\t."));
    }
    @Test void variableRetainedIntronsMergeMembershipAndUseShorterIdentifiers() throws IOException {
        Path file=Files.writeString(dir.resolve("var.gtf"),tx("g","a","+",100,150,200,240)
                +tx("g","b","+",100,152,202,240)+tx("g","span","+",110,230));
        assertEquals(0,run(file,"variable","ioe","--events","RI","--boundary","variable","--threshold","2"));
        assertTrue(rows("variable/events_RI_variable_2.ioe").contains("g;RI:19:150-200:+\tspan\ta,b,span"));
        assertTrue(rows("variable/events_RI_variable_2.ioe").contains("g;RI:19:152-202:+\tspan\ta,b,span"));
        assertEquals(0,run(file,"strict","ioe","--events","RI"));
        assertEquals(1,Files.readAllLines(dir.resolve("strict/events_RI_strict.ioe")).size());
        assertTrue(rows("strict/WARNINGS.txt").contains("No transcript pairs"));
    }
    @Test void poolingSplitsDisjointTranscriptLociAndKeepsAntisenseGenesSeparate() throws IOException {
        Path gtf=dir.resolve("test.gtf.gz");
        try(var zip=new GZIPOutputStream(Files.newOutputStream(gtf))) {
            zip.write((tx("g","left","+",50,100)+tx("g","right","+",500,600)+tx("over","b","+",75,110)
                    +tx("antisense","n","-",75,110)).getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        assertEquals(0,run(gtf,"is","ioi","--pool-genes","true"));
        String content=rows("is/events.ioi");
        assertTrue(content.contains("g_locus1_and_over;left\tleft\tleft,b"));
        assertTrue(content.contains("g_locus2;right\tright\tright"));
        assertTrue(content.contains("antisense;n\tn\tn"));
        assertEquals(5,content.lines().count());
    }
    @Test void isoformPsiSplitsDisconnectedLociAndSumsInTranscriptSpanOrder() throws IOException {
        String input=tx("g","far","+",700,710)+tx("g","late","+",110,160)+tx("g","early","+",100,150)
                +tx("overlapping","neighbor","+",102,120);
        var defs=dir.resolve("psi-definitions");Files.createDirectories(defs);
        try(var reader=new BufferedReader(new StringReader(input))) {
            org.jlinalg.splicing.SuppaEventGenerator.isoformDefinitions(reader,"test.gtf",defs);
        }
        var lines=Files.readAllLines(defs.resolve("events.ioi"));
        assertEquals(List.of("19\toverlapping\toverlapping;neighbor\tneighbor\tneighbor",
                "19\tg_locus1\tg_locus1;early\tearly\tearly,late",
                "19\tg_locus1\tg_locus1;late\tlate\tearly,late",
                "19\tg_locus2\tg_locus2;far\tfar\tfar"),lines.subList(1,lines.size()));
        Path raw=Files.writeString(dir.resolve("unsorted.gtf"),input);
        assertEquals(0,run(raw,"normal-ioi","ioi"));
        assertTrue(rows("normal-ioi/events.ioi").contains("g;far\tfar\tearly,late,far"));
    }

    @Test void missingMalformedAndPreviouslyPublishedDestinationsAreActionable() throws IOException {
        assertEquals(3,run(dir.resolve("missing"),"skipped","ioi"));
        assertTrue(rows("skipped/WARNINGS.txt").contains("SKIP3"));
        Path invalid=Files.writeString(dir.resolve("invalid"),tx("a","x","+",80,70));
        assertEquals(2,run(invalid,"failed","ioe"));
        assertTrue(rows("failed/WARNINGS.txt").contains("Invalid exon interval"));
        assertFalse(Files.exists(dir.resolve("failed/events_SE_strict.ioe")));
        String before=rows("failed/WARNINGS.txt");
        assertEquals(2,run(invalid,"failed","ioi"));
        assertEquals(before,rows("failed/WARNINGS.txt"));
    }
}

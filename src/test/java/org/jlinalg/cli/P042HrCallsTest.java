/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.cli.P042HrCalls.Event;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class P042HrCallsTest {
    @TempDir Path dir;
    private final Map<String,Path> files = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    @BeforeEach void empty() throws IOException {
        for (String key : List.of("snv","ind","fsn","tsb","cnv","pm","delly","melt"))
            put(key,"");
    }

    private void put(String key, String body) throws IOException {
        files.put(key, Files.writeString(dir.resolve(key+".vcf"), HEADER+body));
    }

    private static String row(int pos, String filter, String info) {
        return "chr17\t"+pos+"\t.\tG\tT\t.\t"+filter+"\t"+info+"\n";
    }

    private static Event som(int pos, String gene, String type) {
        return new Event("somatic","chr17",pos,gene,type);
    }

    private static Event ger(int pos, String gene, String type) {
        return new Event("germline","chr17",pos,gene,type);
    }

    private List<Event> read() throws IOException {
        return P042HrCalls.read(files,warnings);
    }

    @Test void somaticPanelConsequenceAndFilterAreLiteral() throws IOException {
        put("snv",row(1,"PASS","CSQ=T|intron_variant|HIGH|BRCA1;")
                + row(2,"PASS","CSQ=T|intron_variant&splice_region_variant|LOW|CHECK2;")
                + row(3,"PASS","CSQ=T|upstream_gene_variant&splice_region_variant|HIGH|BRCA2;")
                + row(4,"PASS","CSQ=T|synonymous_variant|LOW|CHEK2;")
                + row(5,"PASS","CSQ=T|missense_variant|HIGH|OTHER;")
                + row(6,"pass","CSQ=T|missense_variant|HIGH|BRCA1;")
                + row(7,"PASS","CSQ=T|missense_variant|HIGH|brca1;"));
        put("ind",row(1,"PASS","CSQ=T|frameshift_variant|HIGH|RAD51D;")
                + row(2,"q20","CSQ=T|frameshift_variant|HIGH|BRCA2;"));
        assertEquals(List.of(som(2,"CHECK2","PM"),som(4,"CHEK2","PM"),som(1,"RAD51D","PM")),read());
        assertTrue(warnings.isEmpty());
    }

    @Test void preservesBreakpointBlocksAndChromosomeForBreakends() throws IOException {
        put("fsn",row(1,"PASS","CSQ1=T|BRCA1;CSQ2=T|BRCA2;SVTYPE=BND;END=4;CHR2=chr13;POS2=19;")
                + row(2,"PASS","CSQ1=T|ATM;CSQ2=T|ATM;SVTYPE=DUP;END=20;")
                + row(3,"PASS","CSQ1=T|ATM;CSQ2=T|TP53;SVTYPE=DUP;END=21;")
                + row(4,"Low","CSQ1=T|BRCA1;CSQ2=T|TP53;SVTYPE=DEL;END=22;"));
        put("tsb",row(5,"PASS","CSQ1=T|OTHER;CSQ2=T|PALB2;SVTYPE=INV;END=23;"));
        put("delly",row(6,"Low","CSQ1=T|OTHER;CSQ2=T|ATM;SVTYPE=DEL;END=24;")
                + row(7,"PASS","CSQ1=T|ATM;CSQ2=T|BRCA2;SVTYPE=DUP;END=25;"));
        assertEquals(List.of(som(1,"BRCA1","BND"),som(2,"ATM","DUP"),som(19,"BRCA2","BND"),
                som(20,"ATM","DUP"),som(23,"PALB2","INV"),ger(6,"OTHER","DEL"),ger(24,"ATM","DEL")),read());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("BND") && s.contains("CHROM")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("germline") && s.contains("FILTER")));
    }

    @Test void cnvUsesSinglePosAndAnyNonAmpGvmBeforeFigureExclusion() throws IOException {
        put("cnv",row(1,"PASS","SYMBOL=ATM;GVM=AMP_GAIN;END=11;")
                + row(2,"PASS","SYMBOL=BRCA1;GVM=LOSS;END=12;")
                + row(3,"PASS","SYMBOL=BRCA2;GVM=amp;END=13;")
                + row(4,"PASS","SYMBOL=TP53;GVM=LOSS")
                + row(5,"PASS","SYMBOL=OTHER;GVM=LOSS;")
                + row(6,"Low","SYMBOL=PALB2;GVM=LOSS;"));
        assertEquals(List.of(som(2,"BRCA1","BIDEL"),som(3,"BRCA2","BIDEL")),read());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("trailing semicolon")));
    }

    private static String csq(String consequence, String impact, String gene, String label, String acmg) {
        String[] parts = new String[114];
        Arrays.fill(parts,"");
        parts[0]="T"; parts[1]=consequence; parts[2]=impact; parts[3]=gene; parts[112]=label;
        return "CSQ="+String.join("|",parts)+";G_ACMG_class="+acmg+";";
    }

    @Test void germlinePmRoutesAndMeltHaveDifferentIntronRules() throws IOException {
        put("pm",row(1,"Low",csq("missense_variant","LOW","OTHER","Pathogenic","."))
                + row(2,"PASS",csq("intron_variant&splice_region_variant","HIGH","BRCA1",".","."))
                + row(3,"PASS",csq("frameshift_variant","LOW","ATM",".","likely_pathogenic"))
                + row(4,"PASS",csq("intron_variant","HIGH","BRCA2",".","."))
                + row(5,"PASS",csq("upstream_gene_variant","HIGH","ATM",".","."))
                + row(6,"PASS",csq("missense_variant","Low","TP53","pathogenic","Pathogenic"))
                + row(7,"PASS",csq("missense_variant","LOW","CHEK2","Likely_pathogenic",".")));
        put("melt",row(8,"PASS","CSQte=T|intron_variant&splice_region_variant|HIGH|BRCA1;SVTYPE=INS;")
                + row(9,"Low","CSQte=T|coding|LOW|OTHER;SVTYPE=INS;")
                + row(10,"PASS","CSQte=T|upstream_gene_variant|HIGH|ATM;SVTYPE=INS;"));
        assertEquals(List.of(ger(1,"OTHER","PM"),ger(2,"BRCA1","PM"),ger(3,"ATM","PM"),
                ger(7,"CHEK2","PM"),ger(9,"OTHER","INS")),read());
    }

    @Test void preservesSourceInfoExtractionInGzip() throws IOException {
        Path path = dir.resolve("calls.vcf.gz");
        String body = HEADER + row(1,"PASS","CSQ=T|missense|HIGH|BRCA2")
                + row(2,"PASS","MORE_CSQ=T|missense|HIGH|ATM|a,T|coding|HIGH|BRCA2;")
                + row(3,"PASS","CSQ=T|coding|HIGH|;") + row(4,"PASS",".");
        try (var out = new GZIPOutputStream(Files.newOutputStream(path))) { out.write(body.getBytes(UTF_8)); }
        files.put("snv",path);
        assertEquals(List.of(som(2,"ATM","PM")),read());
        for (String text : List.of("trailing semicolon","suffix","missing annotations","comma-separated"))
            assertTrue(warnings.stream().anyMatch(s -> s.contains(text)),text);
    }

    @Test void malformedInputCannotSilentlyProduceACompleteSet() throws IOException {
        assertTrue(read().isEmpty());
        put("delly",row(1,"PASS","CSQ1=T|BRCA1;CSQ2=T|BRCA2;SVTYPE=BND;END=2;POS2=7"));
        assertTrue(assertThrows(IOException.class,this::read).getMessage().contains("POS2"));
        put("delly",row(1,"PASS","CSQ1=T|BRCA1;CSQ2=T|BRCA2;END=2;SVTYPE=DEL"));
        assertTrue(assertThrows(IOException.class,this::read).getMessage().contains("SVTYPE"));
        put("delly",row(0,"PASS","."));
        assertThrows(IOException.class,this::read);
        put("delly","chr1\t1\n");
        assertThrows(IOException.class,this::read);
        Files.writeString(files.get("delly"),"##fileformat=VCFv4.2\n");
        assertThrows(IOException.class,this::read);
        files.remove("delly");
        assertThrows(NoSuchFileException.class,this::read);
    }
}

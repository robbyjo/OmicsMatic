/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class RapidoPlinkTest {
    private static final String Q="CHR SNP BP NMISS BETA SE R2 T P\n";
    private static final String F="CHR SNP A1 A2 MAF NCHROBS\n";
    private static final String Q1="1 rs1 123 200 -.15 .05 .02 -3 .003\n";
    private static final String F1="1 rs1 C A .4 400\n";
    private static final String OR="CHR SNP BP A1 F_A F_U A2 CHISQ P OR SE\n";
    @TempDir Path tmp;
    private final Map<String,Object> m=new HashMap<>();
    private final List<String> warnings=new ArrayList<>();

    private RapidoPlink.Data read(String assoc,String freq) throws IOException {
        var a=Files.writeString(tmp.resolve("input.assoc"),assoc);
        var f=tmp.resolve("input.frq.gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(f))) {
            out.write(freq.getBytes(StandardCharsets.UTF_8));
        }
        return RapidoPlink.read(Map.of("assoc",a.toString(),"freq",f.toString()),m,warnings);
    }

    @Test void studyProjectionSortedByNumericChromosomeAndId() throws IOException {
        var result=read("  "+Q+"10 rs2 109 300 0.3 0.11 .002 2.7273 .007\n\n"
                +"  2\trs8 140 400 -.02 .03 .0001 -.6667 .505\n2 rs21 12 100 .1 .1 .001 1 .32\n"+Q1,
                F+"2 rs8 A G .2 800\n"+F1+"2 rs21 C G .3 200\n10 rs2 G A .41 600\n");
        assertFalse(result.binary());
        assertEquals(List.of("SNPID","CHR","BP","REF","ALT","BETA","ALT_FREQ","SE","P"),result.columns());
        assertEquals(List.of("rs1","rs21","rs8","rs2"),result.rows().stream().map(r->r[0]).toList());
        assertArrayEquals(new String[]{"rs1","1","123","A","C","-.15",".4",".05",".003"},result.rows().get(0));
        assertEquals("quant",m.get("plink_trait"));
        assertEquals(List.of("CHR","SNP"),m.get("plink_join_columns"));
        assertEquals(4,m.get("merged_rows"));
        assertEquals(FollowupSupport.hash(tmp.resolve("input.assoc")),m.get("assoc_sha256"));
        assertEquals(FollowupSupport.hash(tmp.resolve("input.frq.gz")),m.get("freq_sha256"));
        assertTrue(warnings.stream().anyMatch(s->s.contains("A1")));
    }

    @Test void oddsRatioOverridesExistingBetaBeforeAllKeyMerge() throws IOException {
        var result=read(OR.strip()+" BETA\n1 rs1 123 C .42 .38 A 9.2 .001 2.4 .12 999\n",F+F1);
        assertTrue(result.binary());
        assertEquals("cc",m.get("plink_trait"));
        assertEquals(List.of("CHR","SNP","A1","A2"),m.get("plink_join_columns"));
        assertEquals(Math.log(2.4),Double.parseDouble(result.rows().get(0)[5]));
        assertTrue(warnings.isEmpty());
    }

    @Test void noBetaColumnAndMissingOddsRatio() throws IOException {
        var data=read(OR+"1 rs1 123 C .42 .38 A 9.2 .001 NA .12\n",F+F1);
        assertEquals("NA",data.rows().get(0)[5]);
    }

    @Test void conflictsAndUnmatchedIdsAreDistinguished() throws IOException {
        var data=read(OR+"1 rs1 123 C .42 .38 A 9.2 .001 2.4 .12\n"
                +"1 rs2 134 G .4 .4 A 0 1 1 .1\n1 rs3 99 G .4 .4 A 0 1 1 .1\n"
                +"1 rs4 99 T .4 .4 C 0 1 1 .1\n",
                F+F1+"1 rs2 A G .4 400\n2 rs3 G A .4 400\n1 rs5 G T .4 400\n");
        assertEquals(1,data.rows().size());
        assertEquals(4,m.get("assoc_rows"));
        assertEquals(4,m.get("freq_rows"));
        assertEquals(1,m.get("assoc_only"));
        assertEquals(1,m.get("freq_only"));
        assertEquals(2,m.get("shared_field_conflicts"));
        assertEquals(Map.of("A1",1,"A2",1,"CHR",1),m.get("conflicts_by_column"));
        assertTrue(warnings.stream().anyMatch(s->s.contains("conflicting")));
    }

    @Test void mergeIncludesAdditionalCommonHeadersInAssociationOrder() throws IOException {
        var data=read("GROUP CHR SNP BP BETA SE P\nQ 2 rs8 9 -.1 .02 .4\n"
                +"Z 1 rs1 123 .2 .1 .1\nA 3 rs2 20 .7 .3 .01\n",
                "CHR SNP BP A1 A2 MAF GROUP\n2 rs8 9.0 A G .17 Q\n1 rs1 123 C A .4 Z\n3 rs2 20 C T .3 B\n");
        assertEquals(List.of("GROUP","CHR","SNP","BP"),m.get("plink_join_columns"));
        assertEquals(Map.of("GROUP",1),m.get("conflicts_by_column"));
        assertEquals(List.of("rs8","rs1"),data.rows().stream().map(r->r[0]).toList());
        assertTrue(data.rows().stream().allMatch(r->r.length==9));
    }

    @Test void leavesMissingMeasurementsForDownstreamHandling() throws IOException {
        var data=read(Q+"1 rs1 NA 0 NA NA NA NA NA\n",F+"1 rs1 C A NA 0\n");
        assertArrayEquals(new String[]{"rs1","1","NA","A","C","NA","NA","NA","NA"},data.rows().get(0));
    }

    @Test void nonOverlappingKeysFail() {
        assertTrue(assertThrows(IOException.class,()->read(Q+Q1,F+F1.replace("rs1","rs2")))
                .getMessage().contains("No variants match"));
    }

    @Test void noAmbiguousIdsInEitherInput() {
        for (boolean left:List.of(true,false)) {
            var ex=assertThrows(IOException.class,()->read(Q+Q1+(left?Q1:""), F+F1+(left?"":F1)));
            assertTrue(ex.getMessage().contains("Duplicate SNP rs1"));
            assertTrue(ex.getMessage().contains(left?"--assoc":"--freq"));
        }
        assertThrows(IOException.class,()->read(Q+Q1+Q1.replace("rs1","rs2")+Q1.replace("rs1","rs2"),F+F1));
    }

    @ParameterizedTest @ValueSource(strings={"0","-3","NaN","Inf","bad"})
    void invalidOddsRatiosFail(String value) {
        assertThrows(IOException.class,()->read(OR+"1 rs1 123 C .42 .38 A 9.2 .001 "+value+" .12\n",F+F1));
    }

    @Test void invalidFieldsFail() {
        assertThrows(IOException.class,()->read(Q.replace(" SE "," BP ")+Q1,F+F1));
        assertThrows(IOException.class,()->read(Q+Q1,F.replace("MAF","FREQ")+F1));
        assertThrows(IOException.class,()->read(Q+Q1,F+F1+"1 rs2 A G .01\n"));
        assertThrows(IOException.class,()->read(Q+Q1.replace("rs1","NA"),F+F1));
        assertThrows(IOException.class,()->read(Q+Q1,F+F1.replace("rs1",".")));
        assertThrows(IOException.class,()->read(OR.replace(" SE","")+"1 rs1 123 C .42 .38 A 9.2 .001 2.4\n",F+F1));
    }
}

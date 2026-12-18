/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.cli.FusionReportInputs.Entry;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class FusionReportInputsTest {
    @TempDir Path dir;
    private static final String JAFFA = "fusion genes,spanning pairs,spanning reads\n";
    private static final String STAR = "#FusionName\tJunctionReadCount\tSpanningFragCount\n";
    private static final String MAP = "KnownGene1\tKnownGene2\tSeedCount\tRescuedCount\n";

    private List<Entry> read(String name, String content) throws IOException {
        return FusionReportInputs.read(name,Files.writeString(dir.resolve("report.txt"),content));
    }

    // Positions in the published table are numbered from one.
    private static String row(int width, Map<Integer,String> fields) {
        String[] row = new String[width];
        Arrays.setAll(row,i->fields.getOrDefault(i+1,"unused"+(i+1)));
        return String.join("\t",row)+"\n";
    }

    @Test void arribaUsesThreeCountsAndKeepsPartnerSpelling() throws Exception {
        String header = row(24,Map.of(1,"#gene1",2,"gene2",12,"split_reads1",
                13,"split_reads2",14,"discordant_mates"));
        String line = row(24,Map.of(1,"a,a2",2,"b-2",12,"1",13,"2",14,"4"));
        assertEquals(List.of(new Entry(1,"a,a2","b-2",7)),read("Arriba",header+line));
        assertThrows(IOException.class,()->read("Arriba",header.replace("split_reads1","other")+line));
        assertThrows(IOException.class,()->read("Arriba",header+line.replace("\t4\t","\t2147483647\t")));
    }

    @Test void ciceroUsesFirstCommaSeparatedSymbolOnEachSide() throws Exception {
        String header = row(28,Map.of(2,"geneA",7,"geneB",13,"readsA",14,"readsB"));
        String line = row(28,Map.of(2,"a,X",7,"b,Y,Z",13,"8",14,"5",25,"100",26,"200"));
        assertEquals(List.of(new Entry(1,"a","b",13)),read("CICERO",header+line));
        assertThrows(IOException.class,()->read("CICERO",header+line.replace("a,X",",X")));
        assertThrows(IOException.class,()->read("CICERO",header.replace("readsB","other")+line));
    }

    @Test void ciceroFinalKeepsUnresolvedSupportOnlyForExactLayout() throws Exception {
        String header = String.join("\t",CiceroTables.FINAL)+"\n";
        assertEquals(55,CiceroTables.FINAL.size());
        String first = row(55,Map.of(2,"NA,X",7,"B",13,"2",14,"5",25,"123",26,"321",55,""));
        String second = row(55,Map.of(2,"A",7,"NA",13,"0",14,"4",29,"72.50"));
        assertEquals(List.of(new Entry(1,"NA","B",7),new Entry(2,"A","NA",4)),
                read("CICERO",header+first+second));
        assertThrows(IOException.class,()->read("CICERO",header.replace("sv_frame_index","other")+first));
        assertThrows(IOException.class,()->read("CICERO",header.replace("score\trating","rating\tscore")+first));
        assertThrows(IOException.class,()->read("CICERO",header+first.replace("NA,X","N/A")));
        assertThrows(IOException.class,()->read("CICERO",header+first.replace("\tB\t","\t.\t")));
        String legacy = String.join("\t",CiceroTables.FINAL.subList(0,28))+"\n";
        assertThrows(IOException.class,()->read("CICERO",legacy+row(28,Map.of(2,"NA",7,"B",13,"2",14,"5"))));
    }

    @Test void fusionMapUsesThirdColumnEvenWithOtherNumericCounts() throws Exception {
        String s = "ID\tRescuedCount\tReported\tKnownGene2\tKnownGene1\n"
                + "r1\t120\t0\tb\ta\nr1\t120\t0\tb\ta\nr2\t3\t91\tB\tA\n";
        assertEquals(List.of(new Entry(1,"a","b",0),new Entry(2,"a","b",0),new Entry(3,"A","B",91)),
                read("FusionMap",s));
    }

    @Test void fusionCatcherDoesNotUseTheUniqueCount() throws Exception {
        String s = "\ufeffGene_2_symbol(3end_fusion_partner)\tSpanning_unique_reads\t"
                + "Gene_1_symbol(5end_fusion_partner)\tSpanning_pairs\r\nB\t30\tA\t 4 \r\n";
        Path file = dir.resolve("report.tsv.gz");
        try (var zip = new GZIPOutputStream(Files.newOutputStream(file))) {
            zip.write(s.getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(List.of(new Entry(1,"A","B",4)),FusionReportInputs.read("FusionCatcher",file));
        assertThrows(IOException.class,()->read("FusionCatcher",s.replace("Spanning_pairs","other")));
    }

    @Test void jaffaUsesCsvAndOriginalOrder() throws Exception {
        String s = "label,fusion genes,spanning pairs,spanning reads\n"
                + "\"dummy, row\",\"A:B\",2,1\n\"dummy \"\"two\"\"\",X:Y,1,5\n";
        assertEquals(List.of(new Entry(1,"A","B",3),new Entry(2,"X","Y",6)),read("JAFFA",s));
    }

    @Test void mapSpliceAcceptsTrailingTabAndDropsOnlyLastComma() throws Exception {
        String s = row(63,Map.of(5,"11",61,"A,B,",62,"X,",63,""))
                + row(62,Map.of(5,"7",61,"X",62,"A,B"));
        assertEquals(List.of(new Entry(1,"A,B","X",11),new Entry(2,"X","A,B",7)),read("MapSplice",s));
    }

    @Test void starFusionUsesJunctionCountAndKeepsInputOrder() throws Exception {
        String s = STAR+"a-b--X\t1\t99\n\nC--D\t9\t2\n";
        assertEquals(List.of(new Entry(1,"a-b","X",1),new Entry(2,"C","D",9)),read("STAR-Fusion",s));
    }

    @Test void validEmptyListsHaveNoRecords() throws Exception {
        assertTrue(read("MapSplice","").isEmpty());
        assertTrue(read("JAFFA",JAFFA).isEmpty());
    }

    @ParameterizedTest @ValueSource(strings={"1.5","-1","NA","NaN","Inf","","+","2e2","2147483648"})
    void rejectUnknownOrInvalidCountWithoutPartialReport(String count) {
        var problem = assertThrows(IOException.class,()->read("FusionMap",
                MAP+"A\tB\t1\t2\nX\tY\t"+count+"\t3\n"));
        assertTrue(problem.getMessage().contains("row 2"));
    }

    @ParameterizedTest @ValueSource(strings={"A","A--","--B","A--B--C","NA--B",".--B","A--N/A"})
    void rejectIncompleteOrAmbiguousPairs(String value) {
        assertThrows(IOException.class,()->read("STAR-Fusion",STAR+value+"\t1\t3\n"));
    }

    @ParameterizedTest @ValueSource(ints={1,61,64})
    void requireOriginalMapSpliceWidth(int width) {
        assertThrows(IOException.class,()->read("MapSplice",row(width,Map.of(5,"3",61,"X",62,"Y"))));
    }

    @ParameterizedTest @ValueSource(strings={"","JAFFA","JAFFA\nx:y,1,2\n",
            "fusion genes,spanning pairs,spanning pairs\nX:Y,1,2\n",
            JAFFA+"A:B,1\n",JAFFA+"A:B,1,2,3\n",JAFFA+"\"A:B,1,2\n",
            JAFFA+"A:B,1,2147483647\n",JAFFA+"A:B:C,1,2\n"})
    void rejectMalformedJaffa(String s) {
        assertThrows(IOException.class,()->read("JAFFA",s));
    }

    @Test void preventWrongPositionalSupportColumnAndUnsupportedTools() {
        assertThrows(IOException.class,()->read("FusionMap","ID\tKnownGene1\tKnownGene2\nr1\tA\t3\n"));
        assertThrows(IOException.class,()->read("Cicero",JAFFA));
        assertThrows(IOException.class,()->read("unknown",MAP));
        assertThrows(IOException.class,()->read("STAR-Fusion",STAR.replace("#FusionName","other")));
    }
}

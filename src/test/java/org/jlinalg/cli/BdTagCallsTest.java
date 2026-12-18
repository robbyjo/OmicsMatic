/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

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

import static org.junit.jupiter.api.Assertions.*;

class BdTagCallsTest {
    @TempDir Path dir;
    private static final String ONE="SampleTag01_hs",TWO="SampleTag02_hs",THREE="SampleTag03_hs";
    private static final String COLUMNS="cell,"+ONE+"_Read_Count,"+TWO+"_Read_Count";
    private static final String HEADER=COLUMNS+"\n";
    private static final String NONE="Undetermined";
    private final List<String> warnings=new ArrayList<>();

    private Map<String,String> predict(String csv) throws IOException {
        var input=Files.writeString(dir.resolve("Sample_Tag_ReadsPerCell.csv"),csv);
        return BdTagCalls.call(input,dir,warnings);
    }

    private Map<String,Map<String,String>> table(String name) throws IOException {
        var lines=Files.readAllLines(dir.resolve("tag-"+name+".tsv"));
        var header=lines.get(0).split("\t",-1);
        assertEquals(header.length,new HashSet<>(Arrays.asList(header)).size());
        var result=new LinkedHashMap<String,Map<String,String>>();
        for (var line:lines.subList(1,lines.size())) {
            var fields=line.split("\t",-1);
            assertEquals(header.length,fields.length);
            var values=new HashMap<String,String>();
            for (int j=0;j<header.length;j++) values.put(header[j],fields[j]);
            assertNull(result.put(fields[0],values));
        }
        return result;
    }

    private static void number(Map<String,String> row,String key,double expected) {
        assertEquals(expected,Double.parseDouble(row.get(key)),1e-12,key);
    }

    private void warning(String text) {
        assertTrue(warnings.stream().anyMatch(w->w.startsWith("WARNING.") && w.contains(text)),warnings.toString());
    }

    @Test void singletsCalibrateButMustStillPassTheMinimum() throws IOException {
        var calls=predict(HEADER+"A,4,0\nB,0,4\nC,8,0\nD,0,8\nE,6,6\nF,3,1\nG,0,0\n");
        assertEquals(Map.of("A",NONE,"B",NONE,"C",ONE,"D",TWO,"E","Multiplet","F",NONE,"G",NONE),calls);
        var model=table("model");
        assertEquals(Set.of(ONE,TWO),model.keySet());
        for (var row:model.values()) {
            assertEquals("4",row.get("fit_singlets"));
            assertEquals("2",row.get("high_quality_singlets"));
            assertEquals("4",row.get("minimum_reads"));
            assertEquals("0",row.get("total_noise"));
            number(row,"noise_fraction",0);
        }
        var predicted=table("predictions");
        assertEquals(List.of("A","B","C","D","E","F","G"),new ArrayList<>(predicted.keySet()));
        calls.forEach((cell,tag)->assertEquals(tag,predicted.get(cell).get("prediction")));
        assertEquals("true",predicted.get("A").get("high_quality"));
        assertEquals("false",predicted.get("F").get("high_quality")); // exactly 75%
        assertEquals(ONE+","+TWO,predicted.get("E").get("top_tags"));
        assertEquals(ONE+","+TWO,predicted.get("E").get("passing_tags"));
        assertEquals("",predicted.get("G").get("top_tags"));
        assertEquals("",predicted.get("G").get("passing_tags"));
        warning("Experimental");
        warning("no noise subtraction");
    }

    @Test void handbookFigure13AccountsForAllOffTagReads() throws IOException {
        // BD Single-Cell Genomics Bioinformatics Handbook, rev. 7, p. 32.
        var header=new StringBuilder("Cell_Index");
        for (int i=1;i<=12;i++)
            header.append(String.format(Locale.ROOT,",SampleTag%02d_hs_Read_Count",i));
        predict(header+"\n525435,0,1,1,630,24,13,2,1,1,2,3,0\n");
        var row=table("predictions").get("525435");
        assertEquals("SampleTag04_hs",row.get("top_tags"));
        assertEquals("630",row.get("top_reads"));
        assertEquals("678",row.get("total_reads"));
        assertEquals("48",row.get("raw_off_top"));
        assertEquals("true",row.get("high_quality"));
        var model=table("model");
        assertEquals(12,model.size());
        assertEquals("0",model.get("SampleTag04_hs").get("noise_reads"));
        number(model.get("SampleTag05_hs"),"noise_fraction",0.5);
    }

    @Test void fractionalCorrectionsAreComparedBeforeRounding() throws IOException {
        // Calibration points (10,1), (20,2), (30,3). Per-tag noise weights are 1/3 and 2/3.
        var calls=predict(HEADER+"a,9,1\nb,2,18\nc,27,3\ntie,10,20\nleft,10,19\nright,10,21\nboth,11,21\n");
        var model=table("model");
        var first=model.get(ONE);
        assertEquals("ols",first.get("fit_mode"));
        assertEquals("3",first.get("fit_singlets"));
        assertEquals("9",first.get("minimum_reads"));
        assertEquals("18",model.get(TWO).get("minimum_reads"));
        number(first,"noise_slope",0.1);
        number(first,"noise_intercept",0);
        number(first,"noise_fraction",1.0/3);
        number(model.get(TWO),"noise_fraction",2.0/3);
        var rows=table("predictions");
        number(rows.get("tie"),ONE+"_residual",9);
        number(rows.get("tie"),TWO+"_residual",18);
        assertEquals(NONE,calls.get("tie"));
        number(rows.get("left"),ONE+"_residual",9+1.0/30);
        number(rows.get("left"),"expected_noise",2.9);
        number(rows.get("left"),"off_top_residual",7.1);
        assertEquals(ONE,calls.get("left"));
        assertEquals(TWO,calls.get("right"));
        assertEquals("Multiplet",calls.get("both"));
    }

    @Test void oneReadDifferenceAboveDoublePrecisionIsPreserved() throws IOException {
        var calls=predict(HEADER+"a,9007199254740992,0\nb,9007199254740993,0\nc,0,4\n");
        assertEquals(NONE,calls.get("a"));
        assertEquals(ONE,calls.get("b"));
        assertEquals("9007199254740993",table("predictions").get("b").get("top_reads"));
    }

    @Test void uncalibratedTagCannotWinOnReadDepthAlone() throws IOException {
        var calls=predict(COLUMNS+","+THREE+"_Read_Count\na,12,0,1\nb,16,0,0\nc,0,10,0\nd,0,9,10\n");
        assertEquals(NONE,calls.get("d"));
        assertEquals(THREE,table("predictions").get("d").get("top_tags"));
        var third=table("model").get(THREE);
        assertEquals("",third.get("minimum_reads"));
        assertEquals("1",third.get("noise_reads"));
        warning("No singlet above 75% for "+THREE);
    }

    @Test void noCalibrationLeavesEveryPredictionUndetermined() throws IOException {
        assertEquals(Map.of("x",NONE,"y",NONE,"z",NONE),predict(HEADER+"x,3,1\ny,2,2\nz,0,0\n"));
        assertEquals("unavailable",table("model").get(ONE).get("fit_mode"));
        warning("No calibration cells");
    }

    @Test void constantDepthUsesMeanOffTagNoise() throws IOException {
        predict(HEADER+"a,9,1\nb,2,8\nc,6,6\n");
        var model=table("model").get(ONE);
        assertEquals("constant_depth",model.get("fit_mode"));
        number(model,"noise_slope",0);
        number(model,"noise_intercept",1.5);
        var row=table("predictions").get("c");
        number(row,"expected_noise",1.5);
        number(row,ONE+"_residual",5);
        number(row,TWO+"_residual",5.5);
        warning("identical depth");
    }

    @Test void boundsTotalNoiseWhileKeepingSignedResiduals() throws IOException {
        // Estimated noise is 3 - 0.1 * depth, outside [0,depth] at depths 2 and 32.
        predict(HEADER+"a,8,2\nb,1,19\nlo,1,1\nhi,16,16\n");
        var rows=table("predictions");
        number(rows.get("lo"),"expected_noise",2);
        number(rows.get("lo"),"off_top_residual",-1);
        number(rows.get("lo"),TWO+"_residual",-1.0/3);
        number(rows.get("hi"),"expected_noise",0);
        warning("2 cells");
    }

    @Test void acceptsGzipCommentsQuotesAndReversedTags() throws IOException {
        var file=dir.resolve("tags.csv.gz");
        var csv="\ufeff################\r\n## BD Rhapsody\r\n\"Cell_Index\",\""+TWO+"_Read_Count\",\""
                +ONE+"_Read_Count\"\r\n\"13\",4,0\r\n\"814\",0,4\r\n\"3486\",\"8\",0\r\n";
        try (var out=new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(csv.getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(Map.of("13",NONE,"814",NONE,"3486",TWO),BdTagCalls.call(file,dir,warnings));
        assertEquals(List.of(TWO,ONE),new ArrayList<>(table("model").keySet()));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "## metadata\n", HEADER, "cell\n1\n",
            "cell,SampleTag01_hs_Read_Count,SampleTag01_hs_Read_Count\n1,1,2\n",
            "cell,SampleTag00_hs_Read_Count\n1,3\n", "cell,SampleTag01_hs\n1,1\n",
            HEADER+"1,2,3\n1,4,5\n", HEADER+",1,2\n", HEADER+"A\tB,2,3\n",
            HEADER+"1,2\n", HEADER+"1,2,3,4\n", HEADER+"1,-1,2\n", HEADER+"1,1.5,3\n",
            HEADER+"1,1,\n", HEADER+"1,NaN,2\n", HEADER+"1,9223372036854775808,0\n",
            HEADER+"1,9223372036854775807,1\n"})
    void malformedCountsLeaveNoDiagnostics(String csv) {
        assertThrows(IOException.class,()->predict(csv));
        assertFalse(Files.exists(dir.resolve("tag-model.tsv")));
        assertFalse(Files.exists(dir.resolve("tag-predictions.tsv")));
    }
}

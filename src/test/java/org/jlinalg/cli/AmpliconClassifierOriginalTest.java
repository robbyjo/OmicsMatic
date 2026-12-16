/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AmpliconClassifierOriginalTest {
    @TempDir Path temp;

    private Path table(String... lines) throws IOException {
        return Files.writeString(temp.resolve("submitted.tsv"),"sample\tcycles\tgraph\n"+String.join("\n",lines)+"\n");
    }
    private static String row(String sample,String stem) {
        return sample+"\tparent with space/"+stem+"_cycles.txt\tparent with space/"+stem+"_graph.txt";
    }
    @Test void retainsRealNamesAndAppliesOriginalAaPrefixRule() throws IOException {
        var rows=AmpliconClassifierOriginal.inputs(table(row("clinical1","AA_output_amplicon2"),
                row("clinical2","tumor-B_amplicon12")),false);
        assertEquals("clinical1",rows.get(0).similarityId());
        assertEquals("tumor-B_amplicon12",rows.get(rows.size() - 1).similarityId());
        assertEquals("clinical2_amplicon12",rows.get(rows.size() - 1).prefix());
        assertEquals(temp.resolve("parent with space/tumor-B_amplicon12_graph.txt"),rows.get(rows.size() - 1).graph());
    }
    @Test void rejectsTheDerivedKeysThatStockWouldOverwrite() throws IOException {
        Path path=table(row("one","repeat_amplicon1"),row("two","repeat_amplicon1"));
        assertThrows(IOException.class,()->AmpliconClassifierOriginal.inputs(path,false));
        Path duplicate=table(row("one_amplicon1","first_amplicon1"),row("one","different_amplicon1"));
        assertThrows(IOException.class,()->AmpliconClassifierOriginal.inputs(duplicate,true));
    }
    @Test void invalidIdsAndMismatchAreRejectedBeforeStaging() throws IOException {
        Path path=table(row("../escape","amp_amplicon1"));
        assertThrows(IOException.class,()->AmpliconClassifierOriginal.inputs(path,true));
        Path mismatch=table("name\ta_amplicon1_cycles.txt\ta_amplicon2_graph.txt");
        assertThrows(IOException.class,()->AmpliconClassifierOriginal.inputs(mismatch,false));
    }
    @Test void missingExactReleaseIsRecoverable() {
        var o=Map.of("ref","GRCh37","script",temp.resolve("amplicon_classifier.py").toString(),"data-repo",temp.toString());
        var e=assertThrows(VariantScoreAnalysis.Unavailable.class,()->AmpliconClassifierOriginal.classify(o,temp,
                new LinkedHashMap<>(),new ArrayList<>()));
        assertTrue(e.getMessage().contains("amplicon_classifier.py"));
    }
    @Test void mapsRepeatedAmpliconNumbersToTheCorrectSpecimenAndReturnedBed() throws ReflectiveOperationException, IOException {
        var rows=AmpliconClassifierOriginal.inputs(table(row("TP","TP_amplicon1"),row("R1","R1_amplicon1")),true);
        Path stock=Files.createDirectory(temp.resolve("stock")),beds=Files.createDirectory(stock.resolve("AC_classification_bed_files"));
        Files.createDirectory(stock.resolve("AC_annotated_cycles_files"));
        Files.writeString(stock.resolve("AC_amplicon_classification_profiles.tsv"),
                "sample_name\tamplicon_number\tamplicon_decomposition_class\tecDNA+\tBFB+\tecDNA_amplicons\n"
                +"TP\tamplicon1\tCyclic\tPositive\tNone detected\t1\nR1\tamplicon1\tCyclic\tPositive\tNone detected\t1\n");
        Path bed=Files.writeString(beds.resolve("TP_amplicon1_ecDNA_1_intervals.bed"),"1\t100\t200\n");
        Files.writeString(stock.resolve("AC_features_to_graph.txt"),bed+"\titem2/R1_amplicon1_graph.txt\n");
        var warnings=new ArrayList<String>();
        var inspect=AmpliconClassifierOriginal.class.getDeclaredMethod("inspectClasses",Map.class,Path.class,
                Path.class,java.util.List.class,Map.class,java.util.List.class);
        inspect.setAccessible(true);
        inspect.invoke(null,Map.of("report-complexity","false"),stock,temp,rows,new LinkedHashMap<>(),warnings);
        String map=Files.readString(temp.resolve("feature-graphs.tsv"));
        assertTrue(map.contains("TP_amplicon1_graph.txt")); assertFalse(map.contains("R1_amplicon1_graph.txt"));
        assertTrue(map.contains("ecDNA_1\tTP\tamplicon1")); assertFalse(warnings.isEmpty());
        assertTrue(Files.readString(stock.resolve("AC_features_to_graph.txt")).contains("item2/R1_amplicon1_graph.txt"));
    }
}

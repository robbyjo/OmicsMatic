/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DestructWorkflowTest {
    @TempDir Path dir;
    private Path file(String name,String content) throws IOException { return Files.writeString(dir.resolve(name),content); }
    private int run(String op,String out,String... args) {
        var argv=new ArrayList<>(List.of(op,"--out",dir.resolve(out).toString()));argv.addAll(List.of(args));
        return DestructCli.run(argv.toArray(String[]::new),System.out,System.err);
    }

    @Test void missingRuntimeSkipsAndDuplicateBamsFailBeforeCalling() throws Exception {
        Path bam=file("aligned.bam","fixture"),samples=file("inputs.tsv","library\tbam\nA\taligned.bam\n");
        assertEquals(3,run("call","missing","--samples",samples.toString(),"--reference",dir.toString(),"--executable",dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        Files.writeString(samples,"library\tbam\nA\taligned.bam\nB\t"+bam+"\n");
        assertEquals(2,run("call","duplicate","--samples",samples.toString(),"--reference",dir.toString()));
        assertFalse(Files.exists(dir.resolve("duplicate/breakpoints.tsv")));
    }

    @Test void globalAndCallerConfigOptionsAreIndependent() throws Exception {
        Path samples=file("samples.tsv","library\tbam\ntumour\taligned.bam\n");
        file("aligned.bam","fixture");
        Path config=file("chromosomes.py","chromosomes=['20']\n");
        Path out=dir.resolve("config-probe");
        assertEquals(3,JLinAlgCli.run(new String[]{"destruct","call","--samples",samples.toString(),
                "--reference",dir.toString(),"--caller-config",config.toString(),"--executable",dir.resolve("absent").toString(),
                "--out",out.toString(),"--no-config","--no-log"}));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("DESTRUCT_EXECUTABLE"));
    }

    @Test void validatesJointSchemaWithoutConflatingFragmentEndsAndPredictions() throws Exception {
        file("breakpoints.tsv","prediction_id\tchromosome_1\tposition_1\tchromosome_2\tposition_2\ttype\tnum_reads\n7\t1\t10\t1\t30\tdeletion\t1\n");
        Path libs=file("libraries.tsv","prediction_id\tlibrary\tnum_reads\tnum_unique_reads\n7\tB\t1\t1\n");
        file("reads.tsv","7\t1\t31\t1\tA\tI\t+\tFalse\n7\t1\t31\t2\tT\tI\t+\tFalse\n");
        Map<String,Object> manifest=new HashMap<>();
        DestructCall.validate(dir,Set.of("A","B"),manifest,new ArrayList<>());
        assertEquals(2L,manifest.get("read_end_rows"));
        Files.writeString(libs,"prediction_id\tlibrary\tnum_reads\tnum_unique_reads\n8\tB\t1\t1\n");
        assertThrows(IOException.class,()->DestructCall.validate(dir,Set.of("A","B"),manifest,new ArrayList<>()));
    }

    @Test void intervalEndpointSpanAndWindowCriteriaRemainDistinct() throws Exception {
        String header="prediction_id\tsingle_population\tn_samples\tchromosome_1\tposition_1\tchromosome_2\tposition_2\ttype\n";
        Path calls=file("review.tsv",header+"1\tA\t1\t8\t10\t8\t20\tduplication\n2\tA\t1\t8\t5\t8\t15\tduplication\n"
                +"3\tA\t1\t8\t5\t8\t35\tdeletion\n4\tNA\t2\t8\t10\t8\t11\tdeletion\n5\tA\t1\t8\t20\t8\t20\tdeletion\n");
        Path bins=file("bins.csv","chr,start,end,amplicon_id\n8,0,30,8:0-40\n8,31,40,8:0-40\n");
        Path reg=file("regions.tsv","chromosome\tstart\tend\n8\t10\t18\n8\t15\t20\n");
        assertEquals(0,run("region-summary","summ","--input",calls.toString(),"--bins",bins.toString(),"--regions",reg.toString(),
                "--chromosome","8","--bin-start-before","31"));
        List<String> rows=Files.readAllLines(dir.resolve("summ/events.tsv"));
        assertEquals(5,rows.size());
        assertTrue(rows.get(1).endsWith("\t10\t10\ttrue\ttrue\ttrue\ttrue\t1.0\ttrue\ttrue"));
        assertTrue(rows.get(2).endsWith("\t10\t5\tfalse\ttrue\ttrue\tfalse\t0.5\ttrue\ttrue"));
        assertTrue(rows.get(3).endsWith("\tfalse\ttrue"));
        assertTrue(rows.get(4).contains("\tfalse\tNA\ttrue\ttrue"));
        assertEquals("A\t1\t0\t2\t2\t1\t2\t2\t0\tNA",Files.readAllLines(dir.resolve("summ/counts.tsv")).get(1));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TopmedConcordanceTest {
    @TempDir Path temp;

    private Path input(String samples,String... records) throws IOException {
        Path path=Files.createTempFile(temp,"data-",".vcf");
        Files.writeString(path,"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            +samples+"\n"+String.join("\n",records)+"\n");
        return path;
    }

    private Path run(Path pred,Path truth) throws IOException {
        Path out=Files.createTempDirectory(temp,"out-");
        TopmedConcordance.run(Map.of("vcf",pred.toString(),"truth",truth.toString()),
            out,new HashMap<>(),new ArrayList<>());
        return out;
    }

    private String row(String chr,int pos,String ref,String alt,String info,String fmt,String calls) {
        return String.join("\t",chr,Integer.toString(pos),"marker",ref,alt,".","PASS",info,fmt,calls);
    }

    private List<Map<String,String>> read(Path out,String table) throws IOException {
        var lines=Files.readAllLines(out.resolve(table+".tsv"));
        String[] header=lines.get(0).split("\t");
        List<Map<String,String>> data=new ArrayList<>();
        for (String line:lines.subList(1,lines.size())) {
            String[] fields=line.split("\t",-1);
            Map<String,String> row=new HashMap<>();
            for(int i=0;i<fields.length;i++) row.put(header[i],fields[i]);
            data.add(row);
        }
        return data;
    }

    @Test void matchesNamedPeopleAndComputesPairedMeasurements() throws IOException {
        Path pred=input("A\tB\tC\tD\totherPrediction",
            row("22",1,"C","T","IMPUTED;R2=.81","HDS:DS",".:0\t.:.5\t.:1.5\t.:.\t.:2"),
            row("22",2,"A","T","IMPUTED;TYPED","DS","1\t1\t.\t.\t2"));
        Path truth=input("C\tB\tA\tD\totherTruth",
            row("22",1,"C","T",".","GT:DP","1/1:40\t0|1:30\t0/0:20\t1/0:10\t0/0:8"),
            row("22",2,"A","T",".","GT","0/0\t0/1\t0|.\t.\t1/1"));
        Path out=run(pred,truth);
        var variants=read(out,"variants");
        var r=variants.get(0);
        assertEquals("IMPUTED_ONLY",r.get("origin"));
        assertEquals("3",r.get("paired"));
        assertEquals("4",r.get("shared_samples"));
        assertEquals("1",r.get("missing_ds"));
        assertEquals("0",r.get("missing_truth_gt"));
        assertEquals(27.0/28,Double.parseDouble(r.get("empirical_r2")),1e-15);
        assertEquals(Math.sqrt(1.0/6),Double.parseDouble(r.get("rmse")),1e-15);
        assertEquals(.81,Double.parseDouble(r.get("reported_r2")),0.0);
        assertEquals(1.0/3,Double.parseDouble(r.get("dosage_alt_af")),1e-15);
        assertEquals(.5,Double.parseDouble(r.get("truth_alt_af")),0.0);
        assertEquals("TYPED",variants.get(1).get("origin"));
        assertEquals("1",variants.get(1).get("paired"));
        assertEquals("1",variants.get(1).get("both_missing"));
        assertEquals("NA",variants.get(1).get("empirical_r2"));
        assertEquals("0.0",variants.get(1).get("rmse"));
        assertEquals(List.of("SHARED","SHARED","SHARED","SHARED","IMPUTED_ONLY","TRUTH_ONLY"),
            read(out,"samples").stream().map(x->x.get("membership")).toList());
    }

    @Test void undefinedCorrelationDoesNotSuppressObservedPredictionError() throws IOException {
        Path pred=input("A\tB",
            row("1",4,"G","A","TYPED_ONLY","DS","1\t1"),
            row("1",5,"G","A",".","GT","0/0\t0/1"),
            row("1",6,"G","A","IMPUTED","DS","2\t0"));
        Path truth=input("A\tB",
            row("1",4,"G","A",".","GT","0/0\t1/1"),row("1",5,"G","A",".","GT","0/0\t1/1"),
            row("1",6,"G","A",".","GT","0/0\t1/1"));
        var rows=read(run(pred,truth),"variants");
        assertEquals("NA",rows.get(0).get("empirical_r2"));
        assertEquals("1.0",rows.get(0).get("rmse"));
        assertEquals("TYPED_ONLY",rows.get(0).get("origin"));
        assertEquals("false",rows.get(1).get("format_ds"));
        assertEquals("2",rows.get(1).get("missing_ds"));
        assertEquals("NA",rows.get(1).get("rmse"));
        assertEquals(1,Double.parseDouble(rows.get(2).get("empirical_r2")),1e-15);
        assertEquals("2.0",rows.get(2).get("rmse"));
    }

    @Test void distinguishesPositionAbsenceAlleleMismatchesAndAmbiguousDuplicates() throws IOException {
        String fmt="DS";
        Path pred=input("A",row("1",1,"A","C",".",fmt,"0"),row("1",2,"G","T",".",fmt,"1"),
            row("1",3,"C","A",".",fmt,"1"),row("1",3,"C","A",".",fmt,"2"),
            row("1",4,"A","C",".",fmt,".2"),row("1",4,"A","G",".",fmt,".3"),
            row("X",9,"G","A",".",fmt,"1"));
        Path truth=input("A",row("1",2,"T","G",".","GT","0/0"),row("1",3,"C","A",".","GT","0/1"),
            row("1",4,"A","G",".","GT","0/0"),row("1",4,"A","C",".","GT","1/1"),
            row("1",5,"C","G",".","GT","0/1"),row("1",6,"C","G,T",".","GT","0/1"));
        Path out=run(pred,truth);
        var omitted=read(out,"unmatched").stream().map(x->x.get("reason")).toList();
        assertEquals(1,omitted.stream().filter("ABSENT_FROM_TRUTH"::equals).count());
        assertEquals(1,omitted.stream().filter("ABSENT_FROM_IMPUTED"::equals).count());
        assertEquals(3,omitted.stream().filter("AMBIGUOUS_DUPLICATE_KEY"::equals).count());
        assertEquals(2,omitted.stream().filter("ALLELE_OR_CONTIG_MISMATCH"::equals).count());
        assertTrue(omitted.containsAll(List.of("MULTIALLELIC","NON_AUTOSOMAL_CONTIG")));
        assertEquals(List.of("C","G"),read(out,"variants").stream().map(x->x.get("alt")).toList());
    }

    @Test void requiresSortedInputsAndSharedSampleIdsWithoutChromosomeAliasGuessing() throws IOException {
        Path truth=input("A",row("1",1,"A","T",".","GT","0/1"));
        Path pred=input("A",row("chr1",1,"A","T",".","DS","1"));
        assertTrue(read(run(pred,truth),"variants").isEmpty());
        assertTrue(read(run(pred,truth),"unmatched").stream()
            .allMatch(r->r.get("reason").equals("ALLELE_OR_CONTIG_MISMATCH")));
        Path unsorted=input("A",row("1",10,"A","T",".","DS","1"),row("1",9,"A","T",".","DS","1"));
        assertThrows(IOException.class,()->run(unsorted,truth));
        Path unpaired=input("B",row("1",1,"A","T",".","GT","0/1"));
        assertThrows(IOException.class,()->run(pred,unpaired));
        assertThrows(IOException.class,()->run(truth,truth));
    }
}

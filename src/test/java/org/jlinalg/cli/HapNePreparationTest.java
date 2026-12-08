/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.hapne.HapNeRegions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HapNePreparationTest {
    @TempDir Path dir;
    String diag;
    private int run(String op,String out,String... extra) {
        var args=new ArrayList<>(List.of("hapne-ibd",op,"--build","grch37","--out",dir.resolve(out).toString(),"--no-config"));
        args.addAll(List.of(extra));
        var errors=new ByteArrayOutputStream();
        int code=JLinAlgCli.run(args.toArray(String[]::new),new PrintStream(OutputStream.nullOutputStream()),new PrintStream(errors));
        diag=errors.toString(StandardCharsets.UTF_8);
        return code;
    }
    private static String segment(int start,int end,double cm) {return "A\t1\tB\t2\tchr1\t"+start+"\t"+end+"\t"+cm+"\n";}
    private void gzip(Path path,String data) throws IOException {
        try (var out=new GZIPOutputStream(Files.newOutputStream(path))) {out.write(data.getBytes(StandardCharsets.UTF_8));}
    }
    @Test void genomewideSegmentsHonorReportedLengthAndBoundaries() throws Exception {
        var arm=HapNeRegions.read("grch37").get(0);
        Path p=dir.resolve("all.ibd.gz");
        gzip(p,segment(arm.from(),arm.to(),3)+segment(arm.from(),arm.from()+50,2.999)
               +segment(arm.from(),arm.to(),20.499)+segment(arm.from(),arm.to(),20.5)
               +segment(arm.to(),arm.to()+1,3.5));
        assertEquals(0,run("histogram","genome","--ibd-file",p.toString(),"--min-cm","3"),diag);
        var bins=Files.readAllLines(dir.resolve("genome/HIST/"+arm.name()+".ibd.hist"));
        assertEquals(40,bins.size());
        assertEquals("0.03\t0.035\t1",bins.get(5));
        assertEquals("0.2\t0.205\t1",bins.get(39));
        assertTrue(diag.contains("outside or span"));
        assertEquals(2,run("histogram","strict","--ibd-file",p.toString(),"--outside","error"));
        assertFalse(Files.exists(dir.resolve("strict/HIST")));
        assertEquals(2,run("histogram","same","--ibd-file",p.toString(),"--hbd-file",p.toString()));
    }

    @Test void populationFilterRequiresBothPeopleAndKeepsZeroSegmentPeopleInDenominator() throws Exception {
        var arm = HapNeRegions.read("grch37").get(0);
        Path input = dir.resolve("population.ibd.gz");
        String ab = segment(arm.from(), arm.to(), 3);
        gzip(input, ab + ab.replace("B\t2", "C\t2") + ab.replace("A\t1", "C\t1"));
        Path keep = Files.writeString(dir.resolve("population.iid"), "A\nB\nD\n");
        assertEquals(0, run("histogram", "population", "--ibd-file", input.toString(),
                "--keep", keep.toString(), "--min-cm", "3"), diag);
        var bins = Files.readAllLines(dir.resolve("population/HIST/" + arm.name() + ".ibd.hist"));
        assertEquals("0.03\t0.035\t1", bins.get(5));
        Map<?, ?> manifest = new org.yaml.snakeyaml.Yaml().load(
                Files.readString(dir.resolve("population/manifest.yaml")));
        assertEquals(3, manifest.get("selected_diploid_samples"));
        assertEquals(2, manifest.get("outside_selected_population"));
    }

    @Test void folderInputAccountsForShardsHbdAndMissingArms() throws Exception {
        var arms=HapNeRegions.read("grch37");
        var folder=Files.createDirectory(dir.resolve("calls"));
        String name=arms.get(0).name();
        gzip(folder.resolve(name+".part1.ibd.gz"),"x\t0.5\nx\t0.0\n");
        gzip(folder.resolve(name+".part2.ibd.gz"),"x\t0.999\n");
        gzip(folder.resolve(name+".hbd.gz"),"x\t1.0\n");
        assertEquals(3,run("histogram","incomplete","--segments",folder.toString(),"--cm-column","2"));
        assertTrue(diag.contains("SKIP3") && !Files.exists(dir.resolve("incomplete/HIST")));
        assertEquals(0,run("histogram","review","--segments",folder.toString(),"--cm-column","2","--include-hbd","true","--missing-regions","empty"),diag);
        var bins=Files.readAllLines(dir.resolve("review/HIST/"+name+".ibd.hist"));
        assertEquals("0.005\t0.01\t2",bins.get(0));
        assertEquals("0.01\t0.015\t1",bins.get(1));
        assertTrue(diag.contains("38 arms"));
        byte[] before=Files.readAllBytes(dir.resolve("review/HIST/"+name+".ibd.hist"));
        assertEquals(2,run("histogram","review","--segments",folder.toString(),"--missing-regions","empty"));
        assertArrayEquals(before,Files.readAllBytes(dir.resolve("review/HIST/"+name+".ibd.hist")));
    }

    private static final String VCF="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n";
    private static String site(int pos,String id,String alt,String g) {
        return "chr1\t"+pos+"\t"+id+"\tA\t"+alt+"\t50\tPASS\tAC=4\tGT:DP\t"+g+"\n";
    }
    @Test void splitFiltersOnTheSelectedCohortAndPreservesPhasedHeterozygotes() throws Exception {
        var arm=HapNeRegions.read("grch37").get(0);
        Path vcf=dir.resolve("source.vcf.gz");
        gzip(vcf,VCF+site(arm.from()-1,"outside","T","0|1:5\t0|0:5\t1|0:5")
            +site(arm.from(),"left","T","1|0:3\t0|0:3\t0|1:3")
            +site(arm.from()+1,"other-sample","T","0|0:5\t0|1:5\t0|0:5")
            +site(arm.from()+2,"indel","TC","0|1:4\t1|0:4\t0|0:4")
            +site(arm.to(),"right","G","1/0:2\t0|0:1\t./.:0"));
        Path keep=Files.writeString(dir.resolve("keep"),"#FID IID\n0 C\n0 A\n");
        assertEquals(0,run("split-vcf","split","--vcf",vcf.toString(),"--keep",keep.toString()),diag);
        assertTrue(diag.contains("unphased heterozygotes") && diag.contains("missing genotypes"));
        try (var in=IbdSegments.reader(dir.resolve("split/vcf/"+arm.name()+".vcf.gz"))) {
            var lines=in.lines().filter(s->!s.startsWith("##")).toList();
            assertEquals(3,lines.size());
            assertTrue(lines.get(0).endsWith("\tA\tC"));
            assertEquals("1\t"+arm.from()+"\tleft\tA\tT\t.\t.\t.\tGT\t1|0\t0|1",lines.get(1));
            assertTrue(lines.get(2).endsWith("\tGT\t1/0\t./."));
        }
        assertEquals(39,HapNeRegions.read("grch38").size());
        try (var outputs=Files.list(dir.resolve("split/vcf"))) {assertEquals(39,outputs.count());}
    }
    @Test void malformedCallAndWrongKeepAreActionable() throws Exception {
        var arm=HapNeRegions.read("grch37").get(0);
        Path vcf=Files.writeString(dir.resolve("bad.vcf"),VCF+site(arm.from(),"x","T","0|.:2\t1|0:3\t0|1:3"));
        assertEquals(2,run("split-vcf","bad","--vcf",vcf.toString()));
        assertTrue(diag.contains("half-called"));
        assertFalse(Files.exists(dir.resolve("bad/vcf")));
        assertEquals(3,run("split-vcf","missing","--vcf",dir.resolve("absent.vcf").toString()));
        Path keep=Files.writeString(dir.resolve("absent-iid"),"missing\n");
        assertEquals(2,run("split-vcf","unknown","--vcf",vcf.toString(),"--keep",keep.toString()));
        assertTrue(diag.contains("No selected"));
    }
}

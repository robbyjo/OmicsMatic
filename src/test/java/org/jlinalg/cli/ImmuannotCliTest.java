/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class ImmuannotCliTest {
    @TempDir Path folder;
    private Path out() { return folder.resolve("out"); }
    private Path write(String file, String data) throws IOException {
        return Files.writeString(folder.resolve(file),data);
    }
    private String read(String name) throws IOException { return Files.readString(out().resolve(name)); }
    private String invoke(int expected, String... args) {
        var bytes=new ByteArrayOutputStream();
        try (var dest=new PrintStream(bytes)) {
            assertEquals(expected,ImmuannotCli.run(args,dest,dest),bytes::toString);
        }
        return bytes.toString();
    }
    private void convert(int code,String rows) throws IOException {
        invoke(code,"convert","--samples",write("list","sample\thap1\thap2\n"+rows).toString(),"--out",out().toString());
    }
    private static final String TRANSCRIPT="chr6\tHLA\ttranscript\t1\t4\t.\t+\t.\tgene_name \"HLA-A\"; consensus \"x\"; alleles \"HLA-A*01:02\";\n";
    private static final String BASE="gene\tsample\talleles1\talleles2\n";
    private static final String PRED="gene\tsample\talleles\n";

    @Test void unrelatedAlleleTableCannotBeRewritten() throws IOException {
        Path refs=Files.createDirectory(folder.resolve("refs"));
        Path source=refs.resolve("alleles.csv.gz");
        try (var z=new GZIPOutputStream(Files.newOutputStream(source))) {
            z.write("other data type=gene\n".getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        byte[] before=Files.readAllBytes(source);
        Path copy=folder.resolve("working");
        assertThrows(IOException.class,()->ImmuannotRuntime.stageReference(refs,copy));
        assertArrayEquals(before,Files.readAllBytes(source));
        assertFalse(Files.exists(copy.resolve("alleles.csv.gz")));
    }
    @Test void modes() {
        String help=invoke(0,"--help");
        for (String s:new String[]{"install_immuannot.py","immuannot convert","immuannot compare","SKIP3","FAIL2"})
            assertTrue(help.contains(s));
    }
    @Test void missingInstalledBundleIsASkip() throws IOException {
        assertTrue(invoke(3,"run","--runtime",folder.resolve("absent").toString(),"--out",out().toString()).contains("SKIP3"));
        assertTrue(read("analysis-status.json").contains("skipped"));
        assertTrue(read("WARNINGS.md").contains("install_immuannot.py"));
        assertFalse(Files.exists(out().resolve("baseline.tsv")));
    }
    @Test void extractsOrderedCopiesFromManifestRelativeFiles() throws IOException {
        write("x 1.gtf",TRANSCRIPT);
        write("x 2.gtf","## gene (copy num = 0): HLA-A\n");
        convert(0,"case-01\tx 1.gtf\tx 2.gtf\n");
        assertEquals(BASE+"HLA-A\tcase-01\t01:02\t<MISSING>\n",read("baseline.tsv"));
        assertTrue(read("manifest.yaml").contains("baseline_rows: 1"));
        assertTrue(read("manifest.yaml").contains("input_sha256:"));
        assertTrue(read("WARNINGS.md").contains("ZERO COPY"));
        assertTrue(read("analysis-status.json").contains("completed"));
    }
    @Test void explicitHaploidWithNoGeneCallsIsUnreportable() throws IOException {
        write("empty.gtf","## gene (copy num = 0): HLA-B\n");
        convert(0,"S\tempty.gtf\t.\n");
        assertTrue(read("baseline.tsv").contains("<HAPLOID>"));
        assertTrue(read("WARNINGS.md").contains("NO_RESULT"));
        assertTrue(read("analysis-status.json").contains("no_result"));
    }
    @Test void emptyAnnotationIsFlagged() throws IOException {
        write("a",TRANSCRIPT); write("b","");
        convert(0,"A\ta\tb\n");
        assertTrue(read("WARNINGS.md").contains("EMPTY ANNOTATION"));
    }
    @ParameterizedTest
    @ValueSource(strings={"a\tx\ty\na\tx\ty\n","a\tx\tx\n","a\t.\ty\n","a\tx\n","a\tx\t\n","../a\tx\t.\n"})
    void invalidManifestCannotPublishPartialTables(String rows) throws IOException {
        write("x",TRANSCRIPT); write("y",TRANSCRIPT);
        convert(2,rows);
        assertTrue(read("WARNINGS.md").contains("FAIL2"));
        assertFalse(Files.exists(out().resolve("baseline.tsv")));
    }
    @Test void absentGtfSkipsBatch() throws IOException {
        write("x",TRANSCRIPT);
        convert(3,"A\tx\t.\nB\tmissing\t.\n");
        assertTrue(read("WARNINGS.md").contains("hap1 at line 3"));
        assertFalse(Files.exists(out().resolve("baseline.tsv")));
    }
    @Test void protectsDestination() throws IOException {
        Files.createDirectory(out());
        Files.writeString(out().resolve("baseline.tsv"),"prior");
        invoke(2,"convert","--out",out().toString());
        assertEquals("prior",read("baseline.tsv"));
    }
    @Test void producesScoreAndSummary() throws IOException {
        Path base=write("b",BASE+"HLA-A\tS\t01:01\t02:01\n");
        Path pred=write("p",PRED+"HLA-A\tS\t02:01 37\t01:01 40\n");
        invoke(0,"compare","--baseline",base.toString(),"--predictions",pred.toString(),"--out",out().toString());
        assertTrue(read("scores.tsv").contains("02:01\t02:01\t37\t2\t2\tNA"));
        assertTrue(read("summary.tsv").contains("MHC\t2\t2\t"));
        assertTrue(read("manifest.yaml").contains("shared_pairs: 1"));
    }
    @Test void disjointPairsAreNotASuccess() throws IOException {
        Path base=write("b",BASE+"HLA-A\tS\t01:01\t02:01\n");
        Path pred=write("p",PRED+"HLA-A\tB\t02:01 37\t01:01 40\n");
        invoke(0,"compare","--baseline",base.toString(),"--predictions",pred.toString(),"--out",out().toString());
        assertTrue(read("scores.tsv").contains("<INPUT_MISSING>"));
        assertTrue(read("analysis-status.json").contains("no_result"));
    }
    @Test void acceptsLongWrappedOrUnwrappedAssembly() throws IOException {
        Path raw=write("assembly",">chr6 description\r\n"+"A".repeat(140000)+"\r\nNNN\r\n>chr19\nactg");
        var expected=Map.of("chr6",140003L,"chr19",4L);
        assertEquals(expected,ImmuannotRuntime.assembly(raw));
        Path zip=folder.resolve("compressed");
        try (var output=new GZIPOutputStream(Files.newOutputStream(zip))) { Files.copy(raw,output); }
        assertEquals(expected,ImmuannotRuntime.assembly(zip));
        byte[] b=Files.readAllBytes(zip);
        b[b.length-1]^=1;
        Files.write(zip,b);
        assertThrows(IOException.class,()->ImmuannotRuntime.assembly(zip));
    }
    @ParameterizedTest
    @ValueSource(strings={"","ACGT\n",">x\nACTG\n>x\nACGT\n",">x\n>y\nAGT\n",">x\nACGT\n>y",">x\nA-C\n",">a,b\nACGT\n",">y\rA\n",">\nT\n"})
    void rejectsBrokenAssembly(String text) throws IOException {
        Path p=write("bad",text);
        assertThrows(IOException.class,()->ImmuannotRuntime.assembly(p));
    }
    @Test void coordinateOrHeaderCorruptionIsFatal() throws IOException {
        Path f=folder.resolve("gtf.gz");
        try (var gz=new GZIPOutputStream(Files.newOutputStream(f))) {
            gz.write(("## format: gtf\n"+TRANSCRIPT).getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        assertThrows(IOException.class,()->ImmuannotRuntime.inspect(f,Map.of("chr6",3L)));
        assertThrows(IOException.class,()->ImmuannotRuntime.inspect(f,Map.of("chr6",4L)));
        assertThrows(IOException.class,()->ImmuannotRuntime.inspect(f,Map.of("other",4L)));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantWorkflowTest {
    @TempDir Path tmp;
    static final String XML="""
            <MaxQuantParams>
              <maxQuantVersion>2.4.7.0</maxQuantVersion><numThreads>2</numThreads>
              <matchBetweenRuns>False</matchBetweenRuns><ibaq>True</ibaq><quantMode>1</quantMode>
              <minPepLen>7</minPepLen><peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
              <fastaFiles><FastaFileInfo><fastaFilePath>C:\\private\\db.fasta</fastaFilePath></FastaFileInfo></fastaFiles>
              <filePaths><string>C:\\private\\a.raw</string></filePaths>
              <experiments><string>X</string></experiments><fractions><short>32767</short></fractions>
              <paramGroupIndices><int>0</int></paramGroupIndices><ptms><boolean>False</boolean></ptms>
              <referenceChannel><string/></referenceChannel>
              <fixedCombinedFolder>C:\\private\\combined</fixedCombinedFolder>
              <fixedSearchFolder>C:\\private\\search</fixedSearchFolder>
              <parameterGroups><parameterGroup>
                <lcmsRunType>Standard</lcmsRunType><lfqMode>1</lfqMode><lfqMinRatioCount>2</lfqMinRatioCount>
                <multiplicity>1</multiplicity><isobaricLabels/><enzymes><string>Trypsin/P</string></enzymes>
                <variableModifications/><fixedModifications/><futureSetting>preserve</futureSetting>
              </parameterGroup></parameterGroups>
            </MaxQuantParams>
            """;
    private static final String DIA="""
            <diaPeptidePaths><string>/old/peptides.txt</string></diaPeptidePaths>
            <diaMsmsPaths><string>/old/msms.txt</string></diaMsmsPaths>
            <diaEvidencePaths><string>/old/evidence.txt</string></diaEvidencePaths>
            """;
    Path raw,fasta,out;
    @BeforeEach void inputs() throws IOException {
        raw=Files.createDirectory(tmp.resolve("raw material"));
        fasta=Files.createDirectory(tmp.resolve("db"));
        out=tmp.resolve("output");
        Files.writeString(raw.resolve("a.raw"),"path control");
        Files.writeString(fasta.resolve("db.fasta"),"database path control");
    }
    String run(int expected,String xml,String action,String... rest) throws Exception {
        Path p=tmp.resolve("original.xml");
        if (xml!=null) Files.writeString(p,xml);
        var args=new ArrayList<>(List.of("mqpar","--mqpar",p.toString(),"--out",out.toString(),"--no-log","--no-config"));
        if (!action.isEmpty()) args.addAll(List.of("--action",action));
        if (!action.isEmpty() && !action.equals("inspect"))
            args.addAll(List.of("--raw-dir",raw.toString(),"--fasta-dir",fasta.toString()));
        args.addAll(Arrays.asList(rest));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(expected,ReporterQuantCli.run(args.toArray(String[]::new),log,log),bytes.toString());
        }
        if (xml!=null) assertEquals(xml,Files.readString(p));
        if (expected!=0) assertFalse(Files.exists(out.resolve("runs.tsv")));
        return bytes.toString();
    }
    @Test void offlineDefault() throws Exception {
        String msg=run(0,XML,"");
        assertTrue(msg.contains("OFFLINE") && msg.contains("32767"));
        assertFalse(Files.exists(out.resolve("mqpar.xml")));
        assertEquals("a.raw\tX\t32767\t0\tfalse\t",Files.readAllLines(out.resolve("runs.tsv")).get(1));
        assertFalse(Files.readString(out.resolve("files.tsv")).contains("private"));
    }
    @Test void rebaseWindowsPathsWithoutChangingSettings() throws Exception {
        run(0,XML,"prepare");
        String copy=Files.readString(out.resolve("mqpar.xml"));
        assertFalse(copy.contains("private"));
        assertTrue(copy.contains(raw.toRealPath().toString()) && copy.contains("preserve"));
        assertTrue(copy.contains(out.resolve("combined").toString()));
        assertEquals(3,Files.readAllLines(out.resolve("inputs.tsv")).size());
    }
    @Test void diaOrderAndGroups() throws Exception {
        var folder=Files.createDirectories(tmp.resolve("group-0/library-1"));
        for (String f:List.of("peptides","evidence","msms")) Files.writeString(folder.resolve(f+".txt"),f);
        String msg=run(0,XML.replace("Standard","MaxDIA").replace("</parameterGroup>",DIA+"</parameterGroup>"),
                       "prepare","--library-dir",tmp.toString());
        assertTrue(msg.contains("MaxDIA"));
        assertTrue(Files.readString(out.resolve("mqpar.xml")).contains(folder.resolve("msms.txt").toString()));
        assertEquals(6,Files.readAllLines(out.resolve("inputs.tsv")).size());
    }
    @Test void partialLibraryFails() throws Exception {
        assertTrue(run(2,XML.replace("</parameterGroup>",DIA.substring(DIA.indexOf("<diaMsms"))+"</parameterGroup>"),
                "inspect").contains("Unpaired"));
    }
    @Test void directoryData() throws Exception {
        Path d=Files.createDirectories(raw.resolve("bundle.d/sub"));
        Files.writeString(d.resolve("index.bin"),"control");
        Files.createFile(d.resolve("optional"));
        run(0,XML.replace("a.raw","bundle.d"),"prepare");
        assertTrue(Files.readString(out.resolve("inputs.tsv")).contains("raw/bundle.d/sub/index.bin"));
    }
    @ParameterizedTest @ValueSource(strings={"dry-run","run"})
    void unlicensedRuntimeSkipped(String action) throws Exception {
        assertTrue(run(3,XML,action).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("job")));
    }
    @Test void wrongProgramNameRejected() throws Exception {
        assertTrue(run(2,XML,"run","--program",raw.resolve("a.raw").toString()).contains("MaxQuantCmd"));
    }
    @Test void implicitExecutionRefused() throws Exception {
        assertTrue(run(2,XML,"","--program","MaxQuantCmd.exe").contains("explicit"));
    }
    @Test void unknownMode() throws Exception { run(2,XML,"execute"); }
    @Test void missingXML() throws Exception { run(3,null,""); }
    @Test void missingRaw() throws Exception { run(3,XML.replace("a.raw","other.raw"),"prepare"); }
    @Test void externalPluginFailsClosed() throws Exception {
        run(2,XML.replace("</MaxQuantParams>","<pluginFolder>/outside</pluginFolder></MaxQuantParams>"),"prepare");
    }
    @ParameterizedTest @ValueSource(strings={"<string>relative.tsv</string>","relative.tsv"})
    void rejectUnmappedPathList(String value) throws Exception {
        String extra="<diaLibraryPaths>"+value+"</diaLibraryPaths>";
        assertTrue(run(2,XML.replace("</parameterGroup>",extra+"</parameterGroup>"),"prepare").contains("diaLibraryPaths"));
    }
    @ParameterizedTest @ValueSource(booleans={true,false})
    void trackEmptyMember(boolean delete) throws Exception {
        Path d=Files.createDirectory(raw.resolve("bundle.d"));
        Files.writeString(d.resolve("index.bin"),"data");
        Path empty=Files.createFile(d.resolve("optional"));
        Path xml=Files.writeString(tmp.resolve("original.xml"),XML.replace("a.raw","bundle.d"));
        var design=MaxQuantDesign.read(xml);
        var plan=new MaxQuantRelocation.Plan(MaxQuantRelocation.inputs(design),
            Map.of("raw-dir",raw.toString(),"fasta-dir",fasta.toString(),"out",out.toString()));
        Path job=Files.createDirectory(tmp.resolve("job"));
        plan.prepare(design,Files.createDirectory(out),job);
        plan.check();
        assertEquals(0,Files.size(job.resolve("raw/bundle.d/optional")));
        if (delete) Files.delete(empty);
        else Files.writeString(empty,"changed");
        assertThrows(IOException.class,plan::check);
    }
    @Test void emptyDirectoryDataRejected() throws Exception {
        Path d=Files.createDirectory(raw.resolve("bundle.d"));
        Files.createFile(d.resolve("optional"));
        assertTrue(run(2,XML.replace("a.raw","bundle.d"),"prepare").contains("No data"));
    }
    @Test void noOverwriting() throws Exception {
        Files.createDirectory(out);
        Path file=Files.writeString(out.resolve("mqpar.xml"),"retain");
        run(2,XML,"prepare");
        assertEquals("retain",Files.readString(file));
    }
}

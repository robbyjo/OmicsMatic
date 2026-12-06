/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CellProfilerCliTest {
    private static final String HEADER="CellProfiler Pipeline: http://www.cellprofiler.org\nVersion:5\n";
    @TempDir Path base;
    private record Command(int status,String text) { }
    private Command cli(String... args) {
        var output=new ByteArrayOutputStream();
        try (var sink=new PrintStream(output)) {
            var words=new ArrayList<>(List.of("cellprofiler"));words.addAll(Arrays.asList(args));
            return new Command(JLinAlgCli.run(words.toArray(String[]::new),sink,sink),output.toString());
        }
    }
    private Path project(String text) throws IOException {return Files.writeString(base.resolve("example.cppipe"),text);}
    private Path png(Path path) throws IOException {
        Files.createDirectories(path.getParent());
        var im=new BufferedImage(3,2,BufferedImage.TYPE_BYTE_GRAY);im.getRaster().setSample(2,1,0,98);
        assertTrue(ImageIO.write(im,"png",path.toFile()));return path;
    }
    @Test void dispatcherSupportsRunAndNativeMeasure() {
        assertTrue(cli("--help").text().contains("cellprofiler measure"));
        assertEquals(0,cli("run","--help").status());assertEquals(0,cli("measure","--help").status());
        assertEquals(2,cli("bad-method").status());
    }
    @Test void missingInputIsSkippedAndExistingOutputSurvivesRetry() throws Exception {
        Path out=base.resolve("missing");
        String[] args={"run","--pipeline",base.resolve("absent.cpproj").toString(),"--runtime","absent",
                "--version","4.2.5","--image-dir",base.toString(),"--out",out.toString()};
        var run=cli(args); assertEquals(3,run.status(),run.text());
        String warning=Files.readString(out.resolve("WARNINGS.md"));assertTrue(warning.contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("results")));assertEquals(2,cli(args).status());
        assertEquals(warning,Files.readString(out.resolve("WARNINGS.md")));
    }
    @Test void rejectsConflictingSourcesMalformedGroupsAndVersion() {
        var common=List.of("run","--pipeline","x","--runtime","cp","--out",base.resolve("bad").toString());
        for (List<String> flags:List.of(List.of("--version","4.2.5","--image-dir","a","--file-list","b"),
                List.of("--version","4.2.5","--file-list","b","--groups","Plate=P,Plate=Q"),
                List.of("--version","5.0","--file-list","b"),List.of("--version","4.2.6","--image-dir","a","--last","0"))) {
            var args=new ArrayList<>(common);args.addAll(flags);assertEquals(2,cli(args.toArray(String[]::new)).status());
        }
        assertFalse(Files.exists(base.resolve("bad")));
    }
    @Test void projectUsesTheIndexedActiveTextAndNeverEmbeddedFileLocations() throws Exception {
        Path project=base.resolve("saved.cpproj");
        try (var hdf=HdfFile.write(project)) {
            var pipeline=hdf.putGroup("Measurements").putGroup("2023-01-01-11-00-00").putGroup("Experiment")
                    .putGroup("Pipeline_Pipeline");
            pipeline.putDataset("data",new String[]{HEADER+"stale",HEADER+"active"});
            pipeline.putDataset("index",new int[][]{{0,1,2}});
        }
        assertEquals(HEADER+"active",CellProfilerInputs.activePipeline(project));
    }
    @Test void fileListPreservesDirectoriesAndCollectsExportsBesideStagedImages() throws Exception {
        Path project=project(HEADER),images=Files.createDirectory(base.resolve("raw"));
        Path a=png(images.resolve("plateA/img.png")),b=png(images.resolve("plateB/img.png"));
        var list=Files.writeString(base.resolve("list.txt"),"raw/plateA/img.png\n"+b.toUri()+"\n");
        var work=Files.createDirectory(base.resolve("work"));var exports=Files.createDirectory(work.resolve("exports"));
        var staged=CellProfilerInputs.stage(work,project,list,false,base.resolve("result"));
        assertEquals(2,Files.readAllLines(staged.list()).size());
        assertEquals(FollowupSupport.hash(a),FollowupSupport.hash(staged.directory().resolve("plateA/img.png")));
        png(staged.directory().resolve("plateA/new-mask.png"));
        CellProfilerInputs.collectSiblingOutputs(staged,exports);
        assertTrue(Files.isRegularFile(exports.resolve("beside-input/plateA/new-mask.png")));
        assertFalse(Files.exists(images.resolve("plateA/new-mask.png")));
        Files.writeString(staged.directory().resolve("plateB/img.png"),"overwritten");
        assertThrows(IOException.class,()->CellProfilerInputs.collectSiblingOutputs(staged,exports));
        assertTrue(ImageIO.read(b.toFile()).getWidth()>0);
    }
    @Test void detectsManualCurationAndUnsafeOutputPlacement() throws Exception {
        Path images=Files.createDirectory(base.resolve("raw"));png(images.resolve("s.png"));
        Path p=project(HEADER+"EditObjectsManually:[module_num:1|enabled:True|]\n");
        var manual=assertThrows(IOException.class,()->CellProfilerInputs.stage(Files.createDirectory(base.resolve("w1")),p,
                images,true,base.resolve("out")));
        assertTrue(manual.getMessage().contains("GUI"));assertTrue(manual.getMessage().contains("cellprofiler measure"));
        Files.writeString(p,HEADER+"EditObjectsManually:[module_num:1|enabled:False|]\n");
        var blocked=assertThrows(IOException.class,()->CellProfilerInputs.stage(Files.createDirectory(base.resolve("w2")),
                p,images,true,images.resolve("wrong")));
        assertTrue(blocked.getMessage().contains("outside"));
    }
    @Test void relocatesOnlyExternalExportSettingsFromAnAuthorProject() throws Exception {
        String pipe=HEADER+"HasImagePlaneDetails:True\nSaveImages:[module_num:1]\n    Output file location:Elsewhere...|/old/desktop/results\n"+
                "    Base image folder:Elsewhere...|C:/original\n    Image bit depth:16-bit integer\n"+
                "SaveImages:[module_num:2]\n    Output file location:Same folder as image|scaled\n"+
                "ExportToSpreadsheet:[module_num:3]\n    Output file location:Elsewhere...|/old/desktop/results\n"+
                "ExportVarCsv:[module_num:4]\n    Metadata file location:Default Input Folder|reference/metadata\n"+
                "CreateBatchFiles:[module_num:5]\n    Output folder path:/old/batch\n";
        Path source=project(pipe), copy=Files.copy(source,base.resolve("copy.cppipe"));
        var changes=CellProfilerOutputPaths.prepare(copy,base.resolve("exports"));
        String staged=Files.readString(copy);
        assertEquals(5,changes.size()); assertTrue(staged.contains("HasImagePlaneDetails:False")); assertEquals(pipe,Files.readString(source));
        assertEquals(2,staged.split("Default Output Folder sub-folder\\|relocated-1",-1).length-1);
        assertTrue(staged.contains("    Image bit depth:16-bit integer"));
        assertTrue(staged.contains("Same folder as image|scaled")); assertTrue(staged.contains("Default Input Folder|reference/metadata"));
        assertFalse(staged.contains("/old/desktop/results"));
    }
    @Test void auditsImagePayloadAndObjectMeasurementsAndRejectsUnevenRows() throws Exception {
        Path exports=Files.createDirectory(base.resolve("exports"));
        var csv=Files.writeString(exports.resolve("objects.csv"),"ImageNumber,ObjectNumber,Intensity_MeanIntensity_DNA\n1,1,0.25\n1,2,0.75\n");
        png(exports.resolve("mask.png"));
        var audit=CellProfilerExports.audit(exports);
        assertEquals(2,audit.size());
        assertTrue(audit.stream().anyMatch(x->Integer.valueOf(3).equals(x.get("width")) && Integer.valueOf(2).equals(x.get("height"))));
        assertTrue(audit.stream().anyMatch(x->Long.valueOf(2).equals(x.get("rows"))));
        Files.writeString(csv,"ImageNumber,ObjectNumber,AreaShape_Area\n1,2\n");
        assertThrows(IOException.class,()->CellProfilerExports.audit(exports));
    }
    /** Process argument and status fixture only. Original-software qualification runs use the three installed editions. */
    @Test void trustedProcessRunsFromFreshWorkspaceAndPublishesAuditedExports() throws Exception {
        boolean windows=System.getProperty("os.name").startsWith("Windows");
        Path runtime=base.resolve(windows?"test runtime.cmd":"test runtime.sh");
        String body=windows ? """
                @echo off
                if "%~1"=="--version" (
                  echo 4.2.5
                  exit /b 0
                )
                :nextarg
                if "%~1"=="" goto writefiles
                if "%~1"=="-o" set "result=%~2"
                if "%~1"=="-d" set "done=%~2"
                shift
                goto nextarg
                :writefiles
                >"%result%\\Image.csv" echo ImageNumber,Count_Cells
                >>"%result%\\Image.csv" echo 1,2
                >"%done%" echo Complete
                """ : """
                #!/bin/sh
                if [ "$1" = "--version" ]; then echo 4.2.5; exit 0; fi
                while [ "$#" -gt 0 ]; do
                  case "$1" in -o) result="$2" ;; -d) done="$2" ;; esac
                  shift
                done
                printf 'ImageNumber,Count_Cells\\n1,2\\n' > "$result/Image.csv"
                printf 'Complete\\n' > "$done"
                """;
        Files.writeString(runtime,body);
        if (!windows) assertTrue(runtime.toFile().setExecutable(true));
        Path images=Files.createDirectory(base.resolve("input images"));Path input=png(images.resolve("field.png"));
        String digest=FollowupSupport.hash(input);Path out=base.resolve("result");
        var r=cli("run","--pipeline",project(HEADER).toString(),"--runtime",runtime.toString(),"--version","4.2.5",
                "--image-dir",images.toString(),"--out",out.toString());
        assertEquals(0,r.status(),r.text());assertEquals(digest,FollowupSupport.hash(input));
        assertTrue(Files.readString(out.resolve("exports.json")).contains("distinct_image_sets"));
        assertFalse(Files.readString(out.resolve("manifest.yaml")).contains(".jlinalg-followup-"));
        assertTrue(Files.readString(out.resolve("results/Image.csv")).contains("1,2"));
    }
    @Test void defaultImagesFilterCanSeeOwnedCopiesEvenWhenDestinationParentIsHidden() throws Exception {
        Path transaction=Files.createDirectories(base.resolve(".hidden/transaction"));
        Path scratch=CellProfilerCli.newWork(transaction,null);
        try {
            for (Path part:scratch.toRealPath()) assertFalse(part.toString().startsWith("."));
        } finally {Files.delete(scratch);}
        assertThrows(IOException.class,()->CellProfilerCli.newWork(transaction,base.resolve(".hidden").toString()));
    }
    @Test void reportsUnmeasuredExportsWithoutDeclaringAnAnalysisComplete() throws Exception {
        Path folder=Files.createDirectory(base.resolve("metadata"));
        Files.writeString(folder.resolve("experiment.csv"),"Setting,Value\nVersion,4.2.5\n");
        assertThrows(IOException.class,()->CellProfilerExports.audit(folder));
    }
}

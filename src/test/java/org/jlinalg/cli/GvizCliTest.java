/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GvizCliTest {
    @TempDir Path dir;

    private Path manifest(String rows) throws IOException {
        Path file = dir.resolve("manifest.tsv");
        Files.writeString(file,"name\tkind\tfile\n"+rows);
        return file;
    }

    private int run(Path manifest, String output, String... options) {
        var args = new ArrayList<>(List.of("gviz","render","--tracks",manifest.toString(),"--out",dir.resolve(output).toString(),
            "--genome","hg38","--chrom","chr1","--from","100","--to","200"));
        args.addAll(List.of(options));
        return JLinAlgCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test
    void preparesOrderedTracksWithoutRewritingCoordinatesOrMissingValues() throws IOException {
        String gene = "chrom\tstart\tend\tstrand\tgene\ttranscript\texon\tsymbol\tfeature\n";
        Files.writeString(dir.resolve("exons.tsv"),gene
            +"chr1\t100\t100\t-\tG01\tT1\tE1\tNA\tprotein_coding\n"
            +"chr2\t150\t180\t+\tG02\tT2\tE2\tA\texon\n"
            +"chr1\t201\t209\t-\tG01\tT1\tE3\tNA\texon\n");
        try (var zip = new GZIPOutputStream(Files.newOutputStream(dir.resolve("matrix.tsv.gz")))) {
            zip.write("chrom\tstart\tend\tA\tB\nchr1\t99\t100\tNA\t2.0\n".getBytes(StandardCharsets.UTF_8));
        }
        Path file = manifest("Scale\taxis\t\nGenes\tgene\texons.tsv\nActivity\theatmap\tmatrix.tsv.gz\n");
        var data = GvizTracks.prepare(file,"chr1",100,200,Files.createDirectory(dir.resolve("staged")));
        assertEquals(List.of("Scale","Genes","Activity"),data.tracks().stream().map(GvizTracks.Track::name).toList());
        assertEquals(3, data.hashes().size());
        var genes = data.tracks().get(1);
        assertEquals(3,genes.inputRows());
        assertEquals(2,genes.chromRows());
        assertEquals(1,genes.locusRows());
        assertEquals(List.of(gene.stripTrailing(),"chr1\t100\t100\t-\tG01\tT1\tE1\tNA\tprotein_coding",
            "chr1\t201\t209\t-\tG01\tT1\tE3\tNA\texon"),Files.readAllLines(genes.staged()));
        assertEquals("chr1\t99\t100\tNA\t2.0",Files.readAllLines(data.tracks().get(2).staged()).get(1));
    }

    @Test
    void preservesEmptyExonAndSymbolSeparatelyFromLiteralNAForR() throws IOException {
        String header = "chrom\tstart\tend\tstrand\tgene\ttranscript\texon\tsymbol\tfeature";
        String missingExon = "chr1\t100\t109\t-\tG1\tT1\t\tNA\tutr5";
        String missingSymbol = "chr1\t120\t130\t-\tG1\tT1\tNA\t\tCDS";
        Path geneFile = dir.resolve("nullable.tsv");
        Files.write(geneFile,List.of(header,missingExon,missingSymbol));
        Path manifest = manifest("Gene\tgene\tnullable.tsv\n");
        var input = GvizTracks.prepare(manifest,"chr1",99,131,Files.createDirectory(dir.resolve("valid")));
        assertEquals(List.of(header,missingExon,missingSymbol),Files.readAllLines(input.tracks().get(0).staged()));
        Files.write(geneFile,List.of(header,missingExon.replace("\tG1\t","\t\t")));
        assertThrows(IOException.class,()->GvizTracks.prepare(manifest,"chr1",99,131,Files.createDirectory(dir.resolve("nogene"))));
    }

    @Test
    void linksAcceptSuppliedCisSpansAndValidateBothAnchorsAndScores() throws IOException {
        Path links = dir.resolve("links.tsv");
        String header = "chrom\tstart\tend\tchrom2\tstart2\tend2\tscore\n";
        Path file = manifest("E2G\tp153-links\tlinks.tsv\n");
        Files.writeString(links, header + "chr1\t1\t10\tchr1\t210\t210\t0.177\n");
        var data = GvizTracks.prepare(file,"chr1",100,200,Files.createDirectory(dir.resolve("ok")));
        assertEquals(0,data.tracks().get(0).locusRows());
        Files.writeString(links,header.stripTrailing()+"\tstrand\tstrand2\nchr1\t90\t100\tchr1\t210\t210\t0.177\t*\t-\n");
        var stranded = GvizTracks.prepare(file,"chr1",100,200,Files.createDirectory(dir.resolve("stranded")));
        assertEquals(1,stranded.tracks().get(0).locusRows());
        assertTrue(Files.readString(stranded.tracks().get(0).staged()).contains("0.177\t*\t-"));
        for (String bad : List.of("chr1\t1\t10\tchr2\t100\t101\t0.2",
                "chr1\t1\t10\tchr1\t100\t90\t0.2","chr1\t1\t10\tchr1\t100\t110\t1.1",
                "chr1\t0\t10\tchr1\t100\t110\t0.3")) {
            Files.writeString(links,header+bad+"\n");
            assertThrows(IOException.class,()->GvizTracks.prepare(file,"chr1",100,200,Files.createTempDirectory(dir,"bad")));
        }
    }

    @Test
    void badInputFailsBeforeRAndMissingDependenciesAreActionable() throws IOException {
        Path file = manifest("Track\tpoints\tscores.tsv\n");
        Path scores = dir.resolve("scores.tsv");
        String header = "chrom\tstart\tend\tvalue\n";
        Files.writeString(scores,header+"chr1\t100\t100\tNaN\n");
        assertEquals(2,run(file,"bad","--rscript",dir.resolve("absent-R").toString()));
        assertFalse(Files.exists(dir.resolve("bad/results")));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("data row 1"));
        Files.writeString(scores,header+"chr1\t100\t100\t20\n");
        assertEquals(3,run(file,"nor","--rscript",dir.resolve("absent-R").toString()));
        assertTrue(Files.readString(dir.resolve("nor/WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(dir.resolve("nor/results")));
        assertEquals(2,run(file,"nor"));
        assertEquals(3,run(dir.resolve("missing.tsv"),"missing"));
        assertEquals(2,run(file,"wrong-profile","--profile","p227-fusion"));
        assertEquals(2,run(file,"threshold","--link-threshold","1"));
        assertEquals(2,run(file,"unused","--link-threshold",".2"));
    }

    @Test
    void rejectsDuplicateTrackNamesHeadersAndMissingBamIndex() throws IOException {
        Path duplicate = manifest("Scale\taxis\t\nScale\taxis\t\n");
        assertEquals(2,run(duplicate,"duplicate"));
        Files.writeString(dir.resolve("heat.tsv"),"chrom\tstart\tend\tA\tA\n");
        assertEquals(2,run(manifest("Matrix\theatmap\theat.tsv\n"),"badheaders"));
        Files.writeString(dir.resolve("reads.bam"),"missing index");
        assertEquals(3,run(manifest("RNA\talignments\treads.bam\n"),"index"));
        assertTrue(Files.readString(dir.resolve("index/WARNINGS.md")).contains(".bai"));
        assertEquals(2,run(manifest("Scale\taxis\t\n"),"range","--from","200"));
    }

    @Test
    void geneLabelsAndTranscriptCollapseApplyOnlyToStandardGeneTracks() throws IOException {
        var options = new LinkedHashMap<>(Map.of("genome","hg38","chrom","chr1","from","100","to","200"));
        assertFalse(GvizCli.Settings.parse(options).geneLabels());
        assertEquals("none",GvizCli.Settings.parse(options).collapse());
        options.put("gene-labels","true");
        options.put("collapse-transcripts","meta");
        assertTrue(GvizCli.Settings.parse(options).geneLabels());
        assertEquals("meta",GvizCli.Settings.parse(options).collapse());
        options.put("profile","p227-fusion");
        assertThrows(IOException.class,()->GvizCli.Settings.parse(options));
        options.remove("profile");
        options.put("collapse-transcripts","unknown");
        assertThrows(IOException.class,()->GvizCli.Settings.parse(options));
        assertEquals(2,run(manifest("Scale\taxis\t\n"),"labels-on-axis","--gene-labels","true"));
    }

    @Test
    void verifiesImageMetadataOrderedTrackClassesAndOutputHashes() throws IOException {
        var settings = GvizCli.Settings.parse(Map.of("genome","hg38","chrom","chr1","from","100","to","200",
            "format","png","width","2","height","1","dpi","10"));
        Path results = Files.createDirectory(dir.resolve("results"));
        ImageIO.write(new BufferedImage(20,10,BufferedImage.TYPE_INT_RGB),"png",results.resolve("plot.png").toFile());
        String header = "track_index\tname\tkind\tclass\tinput_rows\tchrom_rows\tlocus_rows\tobject_rows\tobject_locus_rows\n";
        Files.writeString(results.resolve("tracks.tsv"),header+"1\tAxis\taxis\tGenomeAxisTrack\t0\t0\t0\t0\t0\n");
        Files.writeString(results.resolve("track-objects.rds"),"test fixture");
        var hashes = new LinkedHashMap<String,String>();
        for (String f : List.of("plot.png","tracks.tsv","track-objects.rds")) hashes.put(f,FollowupSupport.hash(results.resolve(f)));
        var run = new LinkedHashMap<String,Object>(Map.of("version","1.46.1","profile","standard","format","png","genome","hg38","chrom","chr1",
            "from",100,"to",200,"outputs_sha256",hashes,"warnings",List.of(),"status","completed"));
        run.put("gene_labels",false);
        run.put("collapse_transcripts","none");
        Files.writeString(results.resolve("run.json"),RegenieRuntime.json(run));
        var track = List.of(new GvizTracks.Track("Axis","axis",null,0,0,0));
        assertDoesNotThrow(()->GvizCli.verify(results,settings,track,new ArrayList<>()));
        var wrong = List.of(new GvizTracks.Track("Wrong","axis",null,0,0,0));
        assertThrows(IOException.class,()->GvizCli.verify(results,settings,wrong,new ArrayList<>()));
        Path trackCounts = results.resolve("tracks.tsv");
        var gene = List.of(new GvizTracks.Track("Exons","gene",null,462,462,317));
        Files.writeString(trackCounts,header+"1\tExons\tgene\tGeneRegionTrack\t462\t462\t317\t0\t0\n");
        hashes.put("tracks.tsv",FollowupSupport.hash(trackCounts));
        Files.writeString(results.resolve("run.json"),RegenieRuntime.json(run));
        assertThrows(IOException.class,()->GvizCli.verify(results,settings,gene,new ArrayList<>()));
        Files.writeString(trackCounts,header+"1\tExons\tgene\tGeneRegionTrack\t462\t462\t317\t462\t317\n");
        hashes.put("tracks.tsv",FollowupSupport.hash(trackCounts));
        Files.writeString(results.resolve("run.json"),RegenieRuntime.json(run));
        assertDoesNotThrow(()->GvizCli.verify(results,settings,gene,new ArrayList<>()));
        Files.writeString(results.resolve("plot.png"),"damaged");
        assertThrows(IOException.class,()->GvizCli.verify(results,settings,gene,new ArrayList<>()));
    }
}

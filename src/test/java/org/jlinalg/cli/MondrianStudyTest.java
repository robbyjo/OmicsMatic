/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MondrianStudyTest {
    @TempDir Path dir;
    static final List<String> CONDITIONS=List.of("1month_sgFANCM","2month_RP2119","2month_DMSO","T0");

    private Path runs() throws Exception {
        StringBuilder rows=new StringBuilder("run_accession\tstudy_accession\texperiment_accession\tsample_accession\tsample_alias\tlibrary_name\tlibrary_layout\tlibrary_strategy\tscientific_name\tinstrument_model\tsubmitted_ftp\tsubmitted_bytes\tsubmitted_md5\tsubmitted_format\tfastq_ftp\tread_count\tbase_count\n");
        for(int i=0;i<4;i++){
            String id="SRR3995168"+i,lib="COLO320DM_"+CONDITIONS.get(i);
            rows.append(String.join("\t",id,"PRJNA1505691","SRX"+i,"SAMN"+i,lib,"seq_"+lib,"PAIRED","WGS",
                    "Homo sapiens","Illumina NovaSeq X","ftp.sra.ebi.ac.uk/vol1/"+id+"/"+id+".bam","3",
                    "900150983cd24fb0d6963f7d28e17f72","BAM","","0","0")).append('\n');
        }
        return Files.writeString(dir.resolve("runs.tsv"),rows);
    }
    private Path runinfo() throws Exception {
        StringBuilder s=new StringBuilder("Run,BioProject,Experiment,BioSample,SampleName,LibraryName,LibraryLayout,Model,spots,bases,spots_with_mates\n");
        for(int i=0;i<4;i++){
            String lib="COLO320DM_"+CONDITIONS.get(i);
            s.append(String.join(",","SRR3995168"+i,"PRJNA1505691","SRX"+i,"SAMN"+i,lib,"seq_"+lib,
                    "PAIRED","Illumina NovaSeq X","2","60","2")).append('\n');
        }
        return Files.writeString(dir.resolve("sra.csv"),s);
    }
    static int run(String... args){
        var sink=new PrintStream(new ByteArrayOutputStream());
        return MondrianStudy.run(args,sink,sink);
    }
    @Test void crosswalksRawRowsAndSourceFileChecksums() throws Exception {
        var cells=Files.writeString(dir.resolve("cells.csv"),"prediction_id,library,cell_id,comment\n"
                +"1,COLO320DM_T0,A,one\n1,COLO320DM_T0,A,one\n2,COLO320DM_2month_DMSO,A,two\n");
        var bam=Files.createDirectory(dir.resolve("bams"));
        for(int i=0;i<4;i++) Files.writeString(bam.resolve("SRR3995168"+i+".bam"),"abc");
        var out=dir.resolve("out");
        assertEquals(0,run("study","--runs",runs().toString(),"--runinfo",runinfo().toString(),
                "--cell-support",cells.toString(),"--bam-dir",bam.toString(),"--out",out.toString()));
        assertEquals(List.of("run_accession\tlibrary\tcell_id\treleased_support_rows",
                "SRR39951682\tCOLO320DM_2month_DMSO\tA\t1","SRR39951683\tCOLO320DM_T0\tA\t2"),
                Files.readAllLines(out.resolve("cell-support.tsv")));
        assertEquals(5,Files.readAllLines(out.resolve("four-library-inputs.tsv")).size());
        String json=Files.readString(out.resolve("summary.json"));
        assertTrue(json.contains("\"local_bams_md5_verified\": 4"));assertTrue(json.contains("\"ncbi_spots\": 8"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("0 of the four runs"));
    }
    @Test void skipsMissingFileAndRejectsMismatchedMetadata() throws Exception {
        var f=runs();var ncbi=runinfo();
        var skip=dir.resolve("skip");
        assertEquals(3,run("study","--runs",f.toString(),"--bam-dir",dir.resolve("missing").toString(),"--out",skip.toString()));
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("SKIP3"));
        Files.writeString(ncbi,Files.readString(ncbi).replace("SAMN2","unexpected"));
        var bad=dir.resolve("bad");
        assertEquals(2,run("study","--runs",f.toString(),"--runinfo",ncbi.toString(),"--out",bad.toString()));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("SRA/ENA identities disagree"));
        assertFalse(Files.exists(bad.resolve("four-library-inputs.tsv")));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import com.google.gson.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class CbioportalRetrieveTest {
    @TempDir Path tmp;
    static final String REV="0123456789abcdef0123456789abcdef01234567";
    Path source;
    JsonArray index;
    @BeforeEach void fixture() throws IOException {
        source=Files.createDirectory(tmp.resolve("source"));
        Files.createDirectories(source.resolve(".index/pointers"));
        Files.writeString(source.resolve(".index/release"),"cBioPortal/datahub\nfixture\n"+REV+"\n");
        index=new JsonArray();
        add("meta_study.txt","cancer_study_identifier: fixture\nname: Colon: series\n",false);
        add("meta_clinical_sample.txt","cancer_study_identifier: fixture\ngenetic_alteration_type: CLINICAL\ndatatype: SAMPLE_ATTRIBUTES\ndata_filename: s.txt\n",false);
        add("s.txt","#A\tB\nPATIENT_ID\tSAMPLE_ID\nP1\tS1\nP1\tS2\n",true);
        add("meta_expr.txt","cancer_study_identifier: fixture\ngenetic_alteration_type: MRNA_EXPRESSION\ndatatype: CONTINUOUS\nstable_id: rna\ndata_filename: e.txt\n",false);
        add("e.txt","Hugo_Symbol\tEntrez_Gene_Id\tS1\tS2\nA\t1\tNA\t0\nA\t1\t1.1\t\nB\t2\t0\t0\n",true);
        Files.writeString(source.resolve(".index/study.json"),index.toString());
    }
    private void add(String name,String body,boolean lfs) throws IOException {
        Path data=source.resolve(name);Files.writeString(data,body);
        Path git=data;
        if(lfs) {
            git=source.resolve(".index/pointers/"+name);
            Files.writeString(git,"version https://git-lfs.github.com/spec/v1\noid sha256:"+FollowupSupport.hash(data)+"\nsize "+Files.size(data)+"\n");
        }
        var o=new JsonObject();o.addProperty("name",name);o.addProperty("type","file");o.addProperty("path","public/fixture/"+name);
        o.addProperty("sha",CbioportalSource.gitHash(git));o.addProperty("size",Files.size(git));index.add(o);
    }
    private Path retrieve(String name,Map<String,String> extra,List<String> warnings) throws IOException {
        var options=new HashMap<>(Map.of("study","fixture","revision",REV,"source-dir",source.toString()));
        options.putAll(extra);
        Path dir=Files.createDirectory(tmp.resolve(name));CbioportalRetrieve.run(options,dir,new HashMap<>(),warnings);return dir;
    }
    @Test void exportsDuplicateFeaturesMissingZerosAndCoverage() throws IOException {
        var warnings=new ArrayList<String>();
        Path dir=retrieve("first",Map.of("profiles","fixture_rna","genes","A,1,C"),warnings);
        assertEquals("Hugo_Symbol\tEntrez_Gene_Id\tS1\tS2\nA\t1\tNA\t0\nA\t1\t1.1\t\n",Files.readString(dir.resolve("profiles/rna.tsv")));
        assertEquals("sample_id\tpatient_id\nS1\tP1\nS2\tP1\n",Files.readString(dir.resolve("samples.tsv")));
        assertTrue(Files.readString(dir.resolve("gene-matches.tsv")).contains("rna\t1\t2"));
        assertTrue(warnings.stream().anyMatch(x->x.contains("no rows for C")));
        source=dir.resolve("source");
        var replay=retrieve("replay",Map.of("profiles","rna","genes","A,1,C"),new ArrayList<>());
        assertEquals(Files.mismatch(dir.resolve("source-files.tsv"),replay.resolve("source-files.tsv")),-1);
    }
    @Test void refusesChangedPayloadAndPointer() throws IOException {
        Files.writeString(source.resolve("e.txt"),"X",StandardOpenOption.WRITE);
        assertTrue(assertThrows(IOException.class,()->retrieve("a",Map.of("profiles","rna"),new ArrayList<>())).getMessage().contains("LFS"));
        Files.writeString(source.resolve(".index/pointers/e.txt"),"X",StandardOpenOption.WRITE);
        assertTrue(assertThrows(IOException.class,()->retrieve("b",Map.of("profiles","rna"),new ArrayList<>())).getMessage().contains("Git blob"));
    }
    @Test void requiresPinnedRevisionCompletenessAndBound() {
        assertThrows(IOException.class,()->retrieve("bad",Map.of("revision","master"),new ArrayList<>()));
        assertThrows(IOException.class,()->retrieve("small",Map.of("max-bytes","1"),new ArrayList<>()));
        assertThrows(IOException.class,()->retrieve("unknown",Map.of("profiles","missing"),new ArrayList<>()));
        assertThrows(IOException.class,()->retrieve("noProfiles",Map.of("genes","A"),new ArrayList<>()));
    }
    @Test void flagsDuplicateClinicalIdentifiersAndMalformedProfileWidths() throws IOException {
        Path f=tmp.resolve("bad.tsv");
        Files.writeString(f,"PATIENT_ID\tSAMPLE_ID\nP1\tS1\nP2\tS1\n");
        assertThrows(IOException.class,()->CbioportalTables.clinical(f,tmp.resolve("a.tsv"),true,new HashMap<>()));
        Files.writeString(f,"Hugo_Symbol\tS1\tS2\nA\t1\n");
        assertThrows(IOException.class,()->CbioportalTables.profile(f,tmp.resolve("b.tsv"),new HashMap<>()));
    }
    @Test void archiveFallbackSelectsOnlyExpectedRegularMemberAndSize() throws IOException {
        Path archive=tmp.resolve("study.tar.gz");
        byte[] original="public table".getBytes(java.nio.charset.StandardCharsets.UTF_8);
        try(var tar=new org.apache.commons.compress.archivers.tar.TarArchiveOutputStream(
                new java.util.zip.GZIPOutputStream(Files.newOutputStream(archive)))) {
            var entry=new org.apache.commons.compress.archivers.tar.TarArchiveEntry("fixture/data.txt");
            entry.setSize(original.length);tar.putArchiveEntry(entry);tar.write(original);tar.closeArchiveEntry();
        }
        Path output=tmp.resolve("member.txt");
        CbioportalArchive.extract(archive,"fixture/data.txt",original.length,256,output);
        assertArrayEquals(original,Files.readAllBytes(output));
        assertThrows(IOException.class,()->CbioportalArchive.extract(archive,"fixture/missing.txt",original.length,256,output));
        assertThrows(IOException.class,()->CbioportalArchive.extract(archive,"fixture/data.txt",1,256,output));
        assertThrows(IOException.class,()->CbioportalArchive.extract(archive,"fixture/data.txt",original.length,1,output));
    }
}

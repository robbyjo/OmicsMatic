/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class CaddPredictionReferenceTest {
    @Test void completeOriginalReferenceCatalogContainsEveryDeclaredFileAndParent()throws Exception {
        var c=CaddPredictionReference.catalog("GRCh38");assertEquals(14940,c.members().size());assertEquals(13610,c.members().values().stream().filter(v->v.kind().equals("file")).count());assertEquals(1330,c.members().values().stream().filter(v->v.kind().equals("directory")).count());assertEquals(231206587361L,c.bytes());
        for(String required:List.of("reference/reference.fa","reference/reference.fa.fai","vep/homo_sapiens/95_GRCh38/info.txt"))assertEquals("file",c.members().get(required).kind());
    }
    @Test void missingExactAssemblyProfileNeverSelectsAnotherReference() {
        for(String assembly:List.of("hg19","hg38","GRCh37 ","GRCh38 ","GRCh36"))assertThrows(NextflowProcess.Unavailable.class,()->CaddPredictionReference.catalog(assembly));
    }
    @Test void completeGRCh37ReferenceUsesItsOwnWholeOriginalArchiveAndEveryMember()throws Exception {
        var c=CaddPredictionReference.catalog("GRCh37");assertEquals(12656,c.members().size());assertEquals(11914,c.members().values().stream().filter(v->v.kind().equals("file")).count());assertEquals(742,c.members().values().stream().filter(v->v.kind().equals("directory")).count());assertEquals(154439658036L,c.bytes());
        assertEquals(CaddPredictionReference.GRCH37,c.identity());assertNotEquals(CaddPredictionReference.GRCH38,c.identity());
        assertEquals("file",c.members().get("reference/reference.fa").kind());assertEquals("file",c.members().get("reference/reference.fa.fai").kind());
        assertNotEquals(c.members().get("reference/reference.fa").pin(),CaddPredictionReference.catalog("GRCh38").members().get("reference/reference.fa").pin());
    }
    CaddPredictionReference.Catalog fixture(){return new CaddPredictionReference.Catalog("FIXTURE",new Pin(1,"1".repeat(64)),Map.of("data",new CaddPredictionReference.Member("file",new Pin(3,sha(new byte[]{1,2,3}))),"empty",new CaddPredictionReference.Member("directory",null)),3);}
    Map<String,Object> snapshot(){var p=new LinkedHashMap<String,Object>();p.put("schema_version",1);p.put("assembly","FIXTURE");p.put("root","/fixture");p.put("reference_identity",Map.of("bytes",1,"sha256","1".repeat(64)));p.put("full_sha256_verified",true);var states=new LinkedHashMap<String,Object>();states.put("",Map.of("kind","directory","bytes",0,"file_key","root-key","mtime_ns",0));states.put("data",Map.of("kind","file","bytes",3,"file_key","file-key","mtime_ns",0));states.put("empty",Map.of("kind","directory","bytes",0,"file_key","directory-key","mtime_ns",0));p.put("states",states);return p;}
    @Test void wholeSnapshotIncludesEmptyDirectoriesAndStableIdentities()throws Exception {
        var parsed=CaddPredictionReference.parseSnapshot(snapshot(),fixture());assertEquals(3,parsed.states().size());assertTrue(parsed.fullRead());assertEquals("file-key",parsed.states().get("data").key());
    }
    @Test void missingExtraOrChangedSnapshotMembersAndScopeAreRejected()throws Exception {
        for(String kind:List.of("missing","extra","size","key","profile","partial","unknown")){
            var p=snapshot();var states=new LinkedHashMap<String,Object>();for(var e:object(p.get("states")).entrySet())states.put(text(e.getKey()),e.getValue());
            switch(kind){case "missing"->states.remove("empty");case "extra"->states.put("undeclared",states.get("data"));case "size"->states.put("data",Map.of("kind","file","bytes",2,"file_key","file-key","mtime_ns",0));case "key"->states.put("data",Map.of("kind","file","bytes",3,"file_key","null","mtime_ns",0));case "profile"->p.put("reference_identity",Map.of("bytes",1,"sha256","0".repeat(64)));case "partial"->p.put("full_sha256_verified",false);case "unknown"->p.put("allow_missing_tracks",true);default->throw new AssertionError(kind);}
            p.put("states",states);assertThrows(IOException.class,()->CaddPredictionReference.parseSnapshot(p,fixture()));
        }
    }
    @Test void wholeReferenceCapacitiesMustBePositive() {
        assertThrows(IllegalArgumentException.class,()->new CaddPredictionReference.Limits(0,1,1));assertThrows(IllegalArgumentException.class,()->new CaddPredictionReference.Limits(1,0,1));assertThrows(IllegalArgumentException.class,()->new CaddPredictionReference.Limits(1,1,0));
    }
}

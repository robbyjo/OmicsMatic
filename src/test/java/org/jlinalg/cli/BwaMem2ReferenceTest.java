/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.io.CleanupMode;
import static org.junit.jupiter.api.Assertions.*;

class BwaMem2ReferenceTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path temporary;
    BwaMem2Reference.Limits limits(){return new BwaMem2Reference.Limits(1000000,1000000,1000,1000,100,100);}
    Path fixture(String name,boolean gzip)throws Exception {
        Path root=Files.createDirectory(temporary.resolve(name));byte[] fasta=">one comment\r\nAC\r\nGA\r\n".getBytes(java.nio.charset.StandardCharsets.UTF_8);
        if(gzip)try(var output=new GZIPOutputStream(Files.newOutputStream(root.resolve("original.data")))){output.write(fasta);}else Files.write(root.resolve("original.data"),fasta);
        Files.writeString(root.resolve("reference.ann"),"4 1 11\n0 one comment\n0 4 0\n");Files.writeString(root.resolve("reference.amb"),"4 1 0\n");
        // Independently enumerated ACGA => 00 01 10 00; reverse complement TCGT.
        Files.write(root.resolve("reference.pac"),new byte[]{0x18,0,0});Files.write(root.resolve("reference.0123"),new byte[]{0,1,2,0,3,1,2,3});return root;
    }
    BwaMem2Reference.Result audit(Path root,BwaMem2Reference.Limits limits)throws Exception{return BwaMem2Reference.audit(root.resolve("original.data"),root.resolve("reference"),limits,()->{});}
    @Test void completeForwardReverseAndLiteralMetadataPassWithoutMutatingAnyFile()throws Exception {
        Path root=fixture("literal",false);var before=new TreeMap<String,String>();try(var paths=Files.list(root)){for(Path p:paths.toList())before.put(p.getFileName().toString(),NextflowFiles.sha(Files.readAllBytes(p)));}
        var result=audit(root,limits());assertEquals(4,result.bases());assertEquals(0,result.ambiguousBases());assertEquals(List.of(new BwaMem2Reference.Contig("one","comment",0,4,0)),result.contigs());
        var encoded=NextflowFiles.object(NextflowParameters.parse(NextflowJson.json(result.report()),100000,100000));assertEquals(Boolean.FALSE,encoded.get("seeded_ambiguity_filler_is_biological_sequence"));assertEquals(1,NextflowFiles.list(encoded.get("contigs")).size());
        for(var file:before.entrySet())assertEquals(file.getValue(),NextflowFiles.sha(Files.readAllBytes(root.resolve(file.getKey()))));
    }
    @Test void gzipMagicAndCRLFUseTheSameWholeReferenceContract()throws Exception {
        assertEquals(4,audit(fixture("gzip-no-extension",true),limits()).bases());Path terminal=fixture("terminal-CR-at-EOF",false);Files.writeString(terminal.resolve("original.data"),">one comment\r\nACGA\r");assertEquals(4,audit(terminal,limits()).bases());
    }
    @Test void referenceAndIndexCorruptionAreNeverAdmitted()throws Exception {
        for(String kind:List.of("packed-base","packed-padding","packed-remainder","numeric-forward","numeric-reverse","extra-ambiguity","comment","missing-sequence")){
            Path root=fixture(kind,false);
            switch(kind){
                case "packed-base"->Files.write(root.resolve("reference.pac"),new byte[]{0x19,0,0});case "packed-padding"->Files.write(root.resolve("reference.pac"),new byte[]{0x18,1,0});case "packed-remainder"->Files.write(root.resolve("reference.pac"),new byte[]{0x18,0,4});
                case "numeric-forward"->Files.write(root.resolve("reference.0123"),new byte[]{1,1,2,0,3,1,2,3});case "numeric-reverse"->Files.write(root.resolve("reference.0123"),new byte[]{0,1,2,0,0,1,2,3});
                case "extra-ambiguity"->Files.writeString(root.resolve("reference.amb"),"4 1 0\n0 1 N\n");case "comment"->Files.writeString(root.resolve("reference.ann"),"4 1 11\n0 one changed\n0 4 0\n");case "missing-sequence"->Files.writeString(root.resolve("original.data"),">one comment\nACG\n");default->throw new AssertionError(kind);
            }
            assertThrows(IOException.class,()->audit(root,limits()),kind);
        }
    }
    @Test void wholePopulationAndDecodedCapacitiesRefuseBeforeAnyResult()throws Exception {
        Path root=fixture("capacity",false);assertThrows(IOException.class,()->audit(root,new BwaMem2Reference.Limits(1000000,1000000,1000,3,100,100)));assertThrows(IOException.class,()->audit(root,new BwaMem2Reference.Limits(1000000,10,1000,1000,100,100)));assertThrows(IOException.class,()->audit(root,new BwaMem2Reference.Limits(1000000,1000000,2,1000,100,100)));
    }
    @Test void duplicateOrEmptyOriginalContigsAreNotRenamedOrDiscarded()throws Exception {
        Path duplicate=fixture("duplicate",false);Files.writeString(duplicate.resolve("original.data"),">one comment\nAC\n>one comment\nGA\n");assertThrows(IOException.class,()->audit(duplicate,limits()));
        Path empty=fixture("empty",false);Files.writeString(empty.resolve("original.data"),">one comment\n>empty\nACGA\n");assertThrows(IOException.class,()->audit(empty,limits()));
    }
}

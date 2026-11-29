package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProOriginalFilesTest {
    @TempDir Path temporary;
    HicProOriginalFiles fixture(Map<String,String> links)throws Exception{Path file=temporary.resolve("original.tsv");Files.writeString(file,"all original rows\n");return new HicProOriginalFiles(temporary,"/original/linux/output",Map.of("original.tsv",NextflowFiles.pin(file,1000,()->{})),links);}
    @Test void recordedRelativeAliasesResolveWithoutOperatingSystemSymlinks()throws Exception{var source=fixture(Map.of("merged.bam","sub/../original.tsv"));assertEquals(temporary.resolve("original.tsv"),source.file("merged.bam"));source.verify(HicProDataTest.capacity(),()->{});}
    @Test void externalCyclesEscapesAndMissingMembersAreRefused()throws Exception{var source=fixture(Map.of("escape","../elsewhere","external","/credentials/private","cycle1","cycle2","cycle2","cycle1"));for(String member:List.of("escape","external","cycle1","missing"))assertThrows(IOException.class,()->source.file(member));}
    @Test void completePhysicalPopulationRejectsAnExtraOrChangedFile()throws Exception{var source=fixture(Map.of());Files.writeString(temporary.resolve("extra"),"unexpected");assertThrows(IOException.class,()->source.verify(HicProDataTest.capacity(),()->{}));}
}

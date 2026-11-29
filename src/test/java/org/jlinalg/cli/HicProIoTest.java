package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProIoTest {
    @TempDir Path temporary;
    @Test void nativeAndCopyStagesEnforceWholeOwnedByteCapacityAndRetainInputs()throws Exception{var c=HicProDataTest.capacity();var tiny=new HicProRequest.Capacity(c.fileBytes(),c.decodedBytes(),c.lineBytes(),c.reads(),c.fragments(),c.bins(),c.pixels(),3,c.bundleMembers());Files.writeString(temporary.resolve("original"),"complete\n");assertThrows(UncheckedIOException.class,()->HicProIo.bounded(temporary,tiny,()->{}).run());assertEquals("complete\n",Files.readString(temporary.resolve("original")));}
    @Test void existingNativeIntermediatesCountTowardMemberCapacity()throws Exception{var c=HicProDataTest.capacity();var tiny=new HicProRequest.Capacity(c.fileBytes(),c.decodedBytes(),c.lineBytes(),c.reads(),c.fragments(),c.bins(),c.pixels(),c.bundleBytes(),1);Files.writeString(temporary.resolve("one"),"one\n");Files.createDirectory(temporary.resolve("retained-old-run"));assertThrows(UncheckedIOException.class,()->HicProIo.bounded(temporary,tiny,()->{}).run());}
    @Test void externalInputCaptureRequiresNewDisjointOwnedBytes()throws Exception{Path owned=Files.createDirectory(temporary.resolve("owned")),source=temporary.resolve("source");Files.writeString(source,"all input bytes\n");var c=HicProDataTest.capacity();var copied=HicProIo.copy(source,owned.resolve("captured"),owned,c,()->{});assertEquals(16,copied.bytes());assertEquals(Files.readString(source),Files.readString(owned.resolve("captured")));assertThrows(IOException.class,()->HicProIo.copy(owned.resolve("captured"),owned.resolve("again"),owned,c,()->{}));}
}

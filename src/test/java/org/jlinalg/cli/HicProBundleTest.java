package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProBundleTest {
    @TempDir Path temporary;
    @Test void inventoryIncludesEveryEmptyDirectoryAndWholeFile()throws Exception{Files.createDirectory(temporary.resolve("empty"));Files.writeString(temporary.resolve("original"),"complete\n");var inventory=HicProBundle.inventory(temporary,HicProDataTest.capacity(),()->{});assertEquals(Set.of("empty","original"),inventory.keySet());Files.writeString(temporary.resolve("extra"),"extra\n");assertFalse(inventory.equals(HicProBundle.inventory(temporary,HicProDataTest.capacity(),()->{})));}
    @Test void totalByteCapacityCannotAdmitAPrefix()throws Exception{var c=HicProDataTest.capacity();var tiny=new HicProRequest.Capacity(c.fileBytes(),c.decodedBytes(),c.lineBytes(),c.reads(),c.fragments(),c.bins(),c.pixels(),3,c.bundleMembers());Files.writeString(temporary.resolve("original"),"complete\n");assertThrows(IOException.class,()->HicProBundle.inventory(temporary,tiny,()->{}));assertEquals("complete\n",Files.readString(temporary.resolve("original")));}
    @Test void environmentRetainsOriginalRuntimeAndThreadProfile(){var env=HicProBundle.environment("/opt/private-runtime",2);assertEquals("/opt/private-runtime/dependencies/bin:/opt/private-runtime/build-helpers/bin:/usr/bin:/bin",env.get("PATH"));assertEquals("C.UTF-8",env.get("LC_ALL"));assertEquals("/dev/null",env.get("R_PROFILE_USER"));assertEquals("2",env.get("OPENBLAS_NUM_THREADS"));}
}

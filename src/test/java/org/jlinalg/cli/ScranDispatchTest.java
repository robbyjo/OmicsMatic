package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScranDispatchTest {
    @TempDir Path temporary;
    final ByteArrayOutputStream output=new ByteArrayOutputStream(),errors=new ByteArrayOutputStream();
    int run(String...arguments) {return JLinAlgCli.run(arguments,new PrintStream(output),new PrintStream(errors));}

    @Test void commonCommandRoutesQualifiedEditionHelpWithoutR() {
        assertEquals(0,run("scran-tools","--help"));
        assertEquals(ScranToolsCli.HELP,output.toString());
        assertTrue(output.toString().contains("1.28.2/1.30.2/1.34.0"));
        assertTrue(output.toString().contains("SKIP3/exit3"));
        assertEquals("",errors.toString());
    }
    @Test void commonHelpMakesScranDiscoverable() {
        assertEquals(0,run("--help"));
        assertTrue(output.toString().contains("scran-tools --help"));
    }
    @Test void commonSetupExportRetainsAllEditionSourcesWithoutInstalling()throws Exception {
        Path target=temporary.resolve("setup");assertEquals(0,run("scran-tools","--export-setup",target.toString()));
        for(String name:ScranToolsCli.ASSETS)assertArrayEquals(ScranRuntime.resource(name),Files.readAllBytes(target.resolve(name)));
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("skip dependent analysis"));
        assertFalse(Files.exists(target.resolve("COMPLETED.json")));
    }
    @Test void invalidCommonRequestRetainsProminentFailureWithoutCompletedResult()throws Exception {
        Path request=temporary.resolve("invalid.json"),target=temporary.resolve("analysis");Files.writeString(request,"{}");
        assertEquals(2,run("scran-tools","--request",request.toString(),"--out",target.toString()));
        assertTrue(errors.toString().contains("REQUIRED ACTION"));
        assertTrue(Files.readString(target.resolve("FAILURE.json")).contains("FAIL2"));
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(target.resolve("COMPLETED.json")));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

/** Process-contract fixtures. No MaxQuant software or raw scientific data are used. */
class MaxQuantRuntimeTest {
    @TempDir Path dir;

    public static final class Fixture {
        public static void main(String[] args) throws Exception {
            String mode=args[0];
            if (args[1].equals("--version")) {
                System.out.println("MaxQuantCmd version "+(mode.equals("wrong")?"12.4.7.0":"2.4.7.0"));
                return;
            }
            if (!Files.isRegularFile(Path.of(args[1]))) throw new IOException("Expected XML");
            if (mode.equals("exit")) System.exit(4);
            if (args.length==3 && args[2].equals("--dryrun")) {
                System.out.println(switch (mode) {
                    case "empty" -> "usage";
                    case "timestamp" -> "2026-12-20 21:38:20 starting";
                    case "time" -> "12:35:01 finished";
                    default -> "1   sample step";
                });
                return;
            }
            if (args.length!=2) throw new IOException("Unexpected command");
            Path txt=Files.createDirectories(Path.of("raw/combined/txt"));
            Files.writeString(txt.resolve("summary.txt"),"Raw file\tExperiment\tMS\tMS/MS\tMS/MS Identified\n"
                    +"a\tX\t5\t4\t3\nTotal\t\t5\t4\t3\n");
            String params="Parameter\tValue\nVersion\t2.4.7.0\nMatch between runs\tFalse\niBAQ\tTrue\n"
                    +"Min. peptide Length\t7\nPSM FDR\t0.01\nProtein FDR\t0.01\nSite FDR\t0.01\n"
                    +"Peptides used for protein quantification\tRazor\n";
            Files.writeString(txt.resolve("parameters.txt"),params);
            Files.writeString(txt.resolve("proteinGroups.txt"),"Protein IDs\nP1\n");
            if (!mode.equals("missing")) Files.writeString(txt.resolve("evidence.txt"),"Raw file\na\n");
        }
    }
    List<String> command(String mode) throws Exception {
        String exe=System.getProperty("os.name").startsWith("Windows")?"java.exe":"java";
        Path java=Path.of(System.getProperty("java.home"),"bin",exe);
        String testClasses=Path.of(Fixture.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toString();
        return List.of(java.toString(),"-cp",testClasses,Fixture.class.getName(),mode);
    }
    Map<String,Object> execute(String mode,boolean dry) throws Exception {
        var scratch=Files.createDirectory(dir.resolve("job"));
        var file=Files.writeString(scratch.resolve("mqpar.xml"),MaxQuantWorkflowTest.XML);
        var m=new LinkedHashMap<String,Object>();
        MaxQuantRuntime.execute(command(mode),dry,30,MaxQuantDesign.read(file),dir,scratch,m,new ArrayList<>());
        return m;
    }
    @Test void version() throws Exception {
        MaxQuantRuntime.checkVersion(command("version"),dir,"2.4.7.0");
    }
    @Test void mismatchedVersion() {
        assertThrows(VariantScoreAnalysis.Unavailable.class,
                ()->MaxQuantRuntime.checkVersion(command("wrong"),dir,"2.4.7.0"));
    }
    @Test void jobList() throws Exception {
        assertEquals("dry-run",execute("dry",true).get("vendor_step"));
        assertFalse(Files.exists(dir.resolve("combined")));
    }
    @Test void usageDoesNotConstituteSuccess() {
        assertThrows(IOException.class,()->execute("empty",true));
    }
    @Test void dateIsNotAJob() {
        assertThrows(IOException.class,()->execute("timestamp",true));
    }
    @Test void timeIsNotAJob() {
        assertThrows(IOException.class,()->execute("time",true));
    }
    @Test void nonzero() {
        assertTrue(assertThrows(IOException.class,()->execute("exit",false)).getMessage().contains("exited 4"));
    }
    @Test void missingEvidence() {
        assertTrue(assertThrows(IOException.class,()->execute("missing",false)).getMessage().contains("evidence.txt"));
        assertFalse(Files.exists(dir.resolve("combined")));
    }
    @Test void acceptConsistentOutputs() throws Exception {
        var m=execute("complete",false);
        assertEquals("run",m.get("vendor_step"));
        assertTrue(Files.isRegularFile(dir.resolve("combined/txt/proteinGroups.txt")));
        assertTrue(Files.readString(dir.resolve("qc.tsv")).contains("a\t5\t4\t3"));
    }
}

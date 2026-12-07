/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Beast2CliTest {
    @TempDir Path dir;
    private Path model(String logger) throws IOException {
        return Files.writeString(dir.resolve("primate.xml"),"<beast version='2.0'><run spec='MCMC' chainLength='11'>"+logger+"</run></beast>");
    }
    private int cli(String... args) {
        var out=new PrintStream(new ByteArrayOutputStream());
        return Beast2Cli.run(args,out,out);
    }
    @Test void readsReleaseSpecificLoggerSubstitutionsAndSourceCadence() throws Exception {
        Path file=model("<logger fileName='sub/$(filebase).$(seed).log' logEvery='5'/><logger logEvery='100'/>");
        assertEquals("sub/primate.$(seed).log",Beast2Model.inspect(file,4,"2.6.0").logs().get(0).path());
        var current=Beast2Model.inspect(file,4,"2.6.7");
        assertEquals(11,current.chainLength());
        assertEquals(new Beast2Model.LogFile("sub/primate.4.log",5),current.logs().get(0));
    }
    @Test void preventsWritesOutsideOutputAndRejectsUnparsedOutputs() throws Exception {
        for(String xml:new String[]{"<logger fileName='../outside.log'/>","<logger><fileName>/outside</fileName></logger>",
                "<logger fileName='a.log'/><logger fileName='a.log'/>","<plate var='i' range='1,2'><logger fileName='p$(i).log'/></plate>"})
            assertThrows(IOException.class,()->Beast2Model.inspect(model(xml),1,"2.6.7"));
        Path xml=dir.resolve("invalid.xml");
        Files.writeString(xml,"<!DOCTYPE beast><beast><run spec='MCMC' chainLength='1'/></beast>");
        assertThrows(org.xml.sax.SAXException.class,()->Beast2Model.inspect(xml,1,"2.6.7"));
    }
    @Test void verifiesTraceCompletenessWhenChainLengthIsNotDivisible() throws Exception {
        Path f=dir.resolve("trace.log");var logger=new Beast2Model.LogFile("trace.log",5);
        Files.writeString(f,"# BEAST\nSample\tposterior\tclock\t\n0\t-42\t1\t\n5\t-45\t1\t\n10\t-40\t1\t\n");
        Map<String,Object> stats=Beast2Outputs.inspect(f,logger,11);
        assertEquals(3L,stats.get("records"));
        assertEquals(10L,stats.get("last_state"));
        Files.writeString(f,"Sample\tposterior\n0\t-42\n10\t-40\n");
        assertThrows(IOException.class,()->Beast2Outputs.inspect(f,logger,11));
        for(String posterior:new String[]{"-Infinity","not-a-number","1e9999"}) {
            Files.writeString(f,"Sample\tposterior\n0\t"+posterior+"\n");
            assertThrows(IOException.class,()->Beast2Outputs.inspect(f,logger,1));
        }
        Files.writeString(f,"Sample\tposterior\tcategory\n0\t-42.25\tobserved\n");
        assertEquals(1L,Beast2Outputs.inspect(f,logger,1).get("records"));
    }
    @Test void parsesSampledTopologyAndRequiresClosedNexus() throws Exception {
        var logger=new Beast2Model.LogFile("primate.trees",5);
        String prefix="#NEXUS\nBegin trees;\nTranslate 1 A, 2 B;\ntree STATE_0 = (1:1,2:1);\ntree STATE_5 = (1:2,2:2);\n";
        Path file=Files.writeString(dir.resolve("t.trees"),prefix+"End;\n");
        assertEquals(2,Beast2Outputs.inspect(file,logger,8).get("taxa"));
        Files.writeString(file,prefix);
        assertThrows(IOException.class,()->Beast2Outputs.inspect(file,logger,8));
    }
    @Test void requiresFinalStateAndPreservesExistingOutput() throws Exception {
        Path file=Files.writeString(dir.resolve("s"),"<itsabeastystatewerein sample='5'><statenode id='x'>1</statenode></itsabeastystatewerein>");
        assertDoesNotThrow(()->Beast2Outputs.checkpoint(file,5));
        assertThrows(IOException.class,()->Beast2Outputs.checkpoint(file,6));
        Files.writeString(file,"<itsabeastystatewerein sample='5'><statenode id='x'/></itsabeastystatewerein>");
        assertThrows(IOException.class,()->Beast2Outputs.checkpoint(file,5));
        Files.writeString(file,"<itsabeastystatewerein sample='5'><statenode id='x'>1</statenode>");
        assertThrows(org.xml.sax.SAXException.class,()->Beast2Outputs.checkpoint(file,5));
        Path out=Files.createDirectory(dir.resolve("old")), marker=Files.writeString(out.resolve("marker"),"retain");
        assertEquals(2,cli("run-original","--xml",model("<logger fileName='trace.log'/>").toString(),"--release","2.6.0","--out",out.toString()));
        assertEquals("retain",Files.readString(marker));
    }
    @Test void missingOrIncorrectOfficialJarIsActionableAndDoesNotPublishScience() throws Exception {
        Path xml=model("<logger fileName='trace.log'/>"), jar=dir.resolve("missing.jar");
        for(int i=0;i<2;i++) {
            Path out=dir.resolve("run"+i);
            if(i==1) Files.writeString(jar,"wrong digest");
            assertEquals(3,cli("run-original","--xml",xml.toString(),"--release","2.6.0","--beast-jar",jar.toString(),"--out",out.toString()));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
            assertFalse(Files.exists(out.resolve("logs")));
            assertFalse(Files.exists(out.resolve("run.state")));
        }
    }
}

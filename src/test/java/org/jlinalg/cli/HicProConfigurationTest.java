package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
class HicProConfigurationTest {
    static String template()throws Exception{try(var stream=HicProConfigurationTest.class.getResourceAsStream(HicProRuntime.RESOURCE+"original-config-hicpro.txt")){return new String(Objects.requireNonNull(stream).readAllBytes(),StandardCharsets.UTF_8);}}
    @Test void realOriginalTemplateIdentityAndUnexposedSettingsStayIntact()throws Exception{
        String original=template();var pin=new NextflowFiles.Pin(original.getBytes(StandardCharsets.UTF_8).length,NextflowFiles.sha(original.getBytes(StandardCharsets.UTF_8)));assertEquals(new NextflowFiles.Pin(2926,"4f3b54349717fee8333798c48bfcb4ef347dc3d068f35d638b95f1d2f19e7ceb"),pin);
        String rendered=HicProConfiguration.render(original,HicProRequest.science(HicProRequestTest.science()),"/data/new-analysis");assertTrue(rendered.contains("BOWTIE2_IDX_PATH = /data/new-analysis/workspace/reference-index\n"));assertTrue(rendered.contains("BIN_SIZE = 1000 2000\n"));assertTrue(rendered.contains("MIN_INSERT_SIZE = 100\n"));assertTrue(rendered.contains("GET_PROCESS_SAM = 1\n"));assertTrue(rendered.contains("RAW_DIR = rawdata\n"));assertTrue(rendered.contains("REPORT_CAPTURE_REPORTER = 1\n"));assertTrue(rendered.contains("MAX_ITER = 100\n"));
    }
    @Test void dnaseDoesNotInheritRestrictionOrUnrequestedCaptureFiltering()throws Exception{String rendered=HicProConfiguration.render(template(),HicProDataTest.dnase(),"/data/new-analysis");for(String line:List.of("GENOME_FRAGMENT = \n","LIGATION_SITE = \n","MIN_INSERT_SIZE = \n","CAPTURE_TARGET = \n","ALLELE_SPECIFIC_SNP = \n"))assertTrue(rendered.contains(line),line);}
    @Test void unsafeShellPathsAndIncompleteOrRepeatedTemplateKeysFail()throws Exception{
        var science=HicProDataTest.dnase();for(String path:List.of("/data/path with space","/data/a;command","/data/a$HOME","/data/a/../b"))assertThrows(NextflowProcess.Unavailable.class,()->HicProConfiguration.render(template(),science,path));assertThrows(IOException.class,()->HicProConfiguration.render(template().replace("EPS = 0.1\n",""),science,"/data/run"));assertThrows(IOException.class,()->HicProConfiguration.render(template()+"EPS = 0.1\n",science,"/data/run"));
    }
}

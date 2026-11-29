package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProToolsCliTest {
    @TempDir Path temporary;
    @Test void helpDeclaresStrictConvergenceAndPrerequisiteOutcomes(){var text=new ByteArrayOutputStream();assertEquals(0,HicProToolsCli.run(new String[]{"--help"},new PrintStream(text),System.err));String help=text.toString(java.nio.charset.StandardCharsets.UTF_8);assertTrue(help.contains("FAIL2/exit2"));assertTrue(help.contains("SKIP3/exit3"));assertTrue(help.contains("Windows supports saved native verification"));}
    @Test void publicDispatcherReachesTheTypedWorkflowAndItsWarnings(){var text=new ByteArrayOutputStream();assertEquals(0,JLinAlgCli.run(new String[]{"hicpro-tools","--help"},new PrintStream(text),System.err));assertTrue(text.toString(java.nio.charset.StandardCharsets.UTF_8).contains("Any nonconverged requested normalization gives FAIL2/exit2"));}
    @Test void unknownAndRepeatedOptionsCannotLaunchOrCreateOutputs(){Path output=temporary.resolve("out");var error=new ByteArrayOutputStream();int result=HicProToolsCli.run(new String[]{"--request","input","--out",output.toString(),"--out",output.toString()},System.out,new PrintStream(error));assertEquals(2,result);assertFalse(Files.exists(output));assertTrue(error.toString().contains("FAIL2_NO_COMPLETE_HICPRO_RESULT"));}
    @Test void existingOutputAndOriginalInputsArePreserved()throws Exception{Path output=Files.createDirectory(temporary.resolve("existing")),original=temporary.resolve("request.json");Files.writeString(original,"original bytes\n");Files.writeString(output.resolve("unique"),"keep\n");int result=HicProToolsCli.run(new String[]{"--request",original.toString(),"--out",output.toString()},System.out,new PrintStream(OutputStream.nullOutputStream()));assertEquals(2,result);assertEquals("original bytes\n",Files.readString(original));assertEquals("keep\n",Files.readString(output.resolve("unique")));assertFalse(Files.exists(output.resolve("FAILURE.json")));}
    @Test void invalidSavedEvidenceProducesProminentActionWithoutChangingIt()throws Exception{Path saved=Files.createDirectory(temporary.resolve("saved")),scratch=temporary.resolve("scratch");Path request=saved.resolve("request.json");Files.writeString(request,"{}\n");var error=new ByteArrayOutputStream();int result=HicProToolsCli.run(new String[]{"--verify",saved.toString(),"--scratch",scratch.toString()},System.out,new PrintStream(error));assertEquals(2,result);assertEquals("{}\n",Files.readString(request));assertTrue(Files.readString(scratch.resolve("WARNINGS.md")).startsWith("# FAIL2_NO_COMPLETE_HICPRO_RESULT"));assertTrue(Files.readString(scratch.resolve("FAILURE.json")).contains("required_action"));assertFalse(Files.exists(scratch.resolve("COMPLETED.json")));}
}

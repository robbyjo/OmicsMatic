package org.jlinalg.cli;
import java.io.*;
import org.jlinalg.omics.contact.HicProRestrictionClassifier.Kind;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
class HicProAuditTest {
    @Test void sourceInteractionBamMayOnlyAppendTheExactNativeClassTag()throws Exception{var original=HicProDataTest.mapped("same/1",true,false,10);var annotated=original.deepCopy();annotated.setAttribute("CT","VI");HicProAudit.annotation(original,annotated,Kind.VI);assertNull(original.getAttribute("CT"));annotated.setAttribute("CT","DE");assertThrows(IOException.class,()->HicProAudit.annotation(original,annotated,Kind.VI));}
    @Test void aCorrectClassTagCannotHideAlteredCoordinatesOrOriginalReadNames(){var original=HicProDataTest.mapped("same/1",true,false,10);var annotated=original.deepCopy();annotated.setAttribute("CT","VI");annotated.setAlignmentStart(11);assertThrows(IOException.class,()->HicProAudit.annotation(original,annotated,Kind.VI));annotated.setAlignmentStart(10);annotated.setReadName("same");assertThrows(IOException.class,()->HicProAudit.annotation(original,annotated,Kind.VI));}
    @Test void preexistingClassTagIsNeverSilentlyOverwritten(){var original=HicProDataTest.mapped("same/1",true,false,10);original.setAttribute("CT","old");var annotated=original.deepCopy();annotated.setAttribute("CT","VI");assertThrows(IOException.class,()->HicProAudit.annotation(original,annotated,Kind.VI));}
}

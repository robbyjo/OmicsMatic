/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMProgramRecord;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.IOException;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class SamMergeHeaderTest {
    private static SAMFileHeader header(String... names) {
        var h = new SAMFileHeader();
        h.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        for (String name : names) h.addSequence(new SAMSequenceRecord(name, 100));
        return h;
    }

    private static SAMFileHeader lane(String sample) {
        var h = header("chr1");
        var group = new SAMReadGroupRecord("g");
        group.setSample(sample);
        group.setProgramGroup("child");
        h.addReadGroup(group);
        var child = new SAMProgramRecord("child");
        child.setPreviousProgramGroupId("parent");
        child.setCommandLine("step " + sample);
        h.addProgramRecord(child);
        h.addProgramRecord(new SAMProgramRecord("parent"));
        h.addComment(sample);
        return h;
    }

    @Test void suffixesUseInputOrderAndTranslateForwardReferences() throws IOException {
        var a = lane("A");
        var b = lane("B");
        a.addComment("");
        var plan = SamMergeHeader.combine(List.of(a, b, a), 1);
        assertEquals(Map.of("g","g"), plan.groups().get(0));
        assertEquals(Map.of("g","g-055424A4"), plan.groups().get(1));
        assertEquals(Map.of("child","child-3A2CCEF5","parent","parent-6ADB4A65"), plan.programs().get(1));
        assertEquals(Map.of("g","g-2B019719"), plan.groups().get(2));
        assertEquals(Map.of("child","child-4861F4EF","parent","parent-0039E5EF"), plan.programs().get(2));
        var merged = plan.header();
        assertEquals(6, merged.getProgramRecords().size());
        assertEquals(3, merged.getReadGroups().size());
        assertEquals(List.of("@CO\tA","@CO\t","@CO\tB","@CO\tA","@CO\t"), merged.getComments());
        assertEquals("B", merged.getReadGroup("g-055424A4").getSample());
        assertEquals("child-3A2CCEF5", merged.getReadGroup("g-055424A4").getProgramGroup());
        assertEquals("parent-6ADB4A65", merged.getProgramRecord("child-3A2CCEF5").getPreviousProgramGroupId());
        assertEquals("step B", merged.getProgramRecord("child-3A2CCEF5").getCommandLine());
        assertEquals("child", b.getReadGroup("g").getProgramGroup());
        assertEquals("parent", b.getProgramRecord("child").getPreviousProgramGroupId());
        assertTrue(plan.warnings().isEmpty());
    }

    @Test void collisionRetriesConsumeAnotherDrawAndNamespacesAreDistinct() throws IOException {
        var a = header();
        a.addReadGroup(new SAMReadGroupRecord("id"));
        a.addReadGroup(new SAMReadGroupRecord("id-055424A4"));
        var b = header();
        b.addReadGroup(new SAMReadGroupRecord("id"));
        b.addProgramRecord(new SAMProgramRecord("id"));
        var plan = SamMergeHeader.combine(List.of(a, b), 1);
        assertEquals("id-3A2CCEF5", plan.groups().get(1).get("id"));
        assertEquals("id", plan.programs().get(1).get("id"));
        assertEquals("id-15DDB16E", SamMergeHeader.combine(List.of(a, b), 0).groups().get(1).get("id"));
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(a), -1));
    }

    @Test void mergesDictionariesInFirstSeenOrderWithoutMutatingInputs() throws IOException {
        var a = header("a","b");
        var b = header("b","c");
        a.setAttribute("SS", "coordinate:minhash");
        a.setAttribute("GO", "query");
        a.setAttribute("VN", "1.5");
        a.getSequence("b").setAttribute("AS", "first");
        b.getSequence("b").setAttribute("AS", "later");
        b.getSequence("c").setAttribute("SP", "human");
        var merged = SamMergeHeader.combine(List.of(a,b), 1).header();
        assertEquals(3, merged.getSequenceDictionary().size());
        assertEquals("a", merged.getSequence(0).getSequenceName());
        assertEquals("first", merged.getSequence(1).getAttribute("AS"));
        assertEquals("human", merged.getSequence(2).getAttribute("SP"));
        assertEquals(2, merged.getSequence("c").getSequenceIndex());
        assertEquals(1, b.getSequence("c").getSequenceIndex());
        assertNotSame(merged.getSequence("b"), a.getSequence("b"));
        assertEquals("1.5", merged.getAttribute("VN"));
        assertEquals(SAMFileHeader.SortOrder.coordinate, merged.getSortOrder());
        assertNull(merged.getAttribute("SS"));
        assertNull(merged.getAttribute("GO"));
    }

    @Test void rejectsIncompatibleReferenceOrderLengthsAndSorts() {
        var a = header("a", "b");
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(), 1));
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(a,header("b","a")), 1));
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(a,header("c","b")), 1));
        var b = header("b");
        b.getSequence("b").setSequenceLength(99);
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(a,b), 1));
        for (var order : List.of(SAMFileHeader.SortOrder.queryname, SAMFileHeader.SortOrder.duplicate)) {
            a.setSortOrder(order);
            assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(a), 1));
        }
    }

    @Test void rejectsDuplicateIdsInOneHeaderAndBrokenProgramChains() {
        var g = header();
        g.setReadGroups(List.of(new SAMReadGroupRecord("x"), new SAMReadGroupRecord("x")));
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(g), 1));
        var p = header();
        p.setProgramRecords(List.of(new SAMProgramRecord("x"), new SAMProgramRecord("x")));
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(p), 1));
        var h = lane("A");
        h.getProgramRecord("parent").setPreviousProgramGroupId("child");
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(h), 1));
        h.getProgramRecord("parent").setPreviousProgramGroupId("absent");
        assertThrows(IOException.class, () -> SamMergeHeader.combine(List.of(h), 1));
    }

    @Test void anUndefinedProgramNeverBindsToAnotherInputsProgram() throws IOException {
        var h = lane("A");
        h.getReadGroup("g").setProgramGroup("other");
        var b = header("chr1");
        b.addProgramRecord(new SAMProgramRecord("other"));
        var plan = SamMergeHeader.combine(List.of(h,b), 1);
        assertNull(plan.header().getReadGroup("g").getProgramGroup());
        assertEquals("other", h.getReadGroup("g").getProgramGroup());
        assertEquals(1, plan.warnings().size());
        assertTrue(plan.warnings().get(0).contains("other"));
    }
}

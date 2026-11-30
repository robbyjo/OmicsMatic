/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Profile/ELF contracts only; these tests do not execute or qualify imputation. */
final class GlimpseRuntimeTest {
    private static byte[] elf() {
        byte[] raw=new byte[120];ByteBuffer b=ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN);
        b.put(new byte[]{0x7f,'E','L','F',2,1,1});b.putShort(16,(short)2);b.putShort(18,(short)62);
        b.putLong(32,64);b.putShort(54,(short)56);b.putShort(56,(short)1);b.putInt(64,1);
        return raw;
    }
    @Test void preservesBothDistinctOriginalProfilesAndAllTwelveExecutables()throws Exception {
        var one=GlimpseRuntime.profile("1.1.1");var two=GlimpseRuntime.profile("2.0.1");
        assertEquals("c27e90d0f8df6b64c0ecf26af13ad6f112c94a9a",one.get("source_commit"));
        assertEquals("88915f7fdc38ee841a97b1a957f0becf120cc1b4",two.get("source_commit"));
        assertEquals(520,object(one.get("complete_source_payload")).size());
        assertEquals(680,object(two.get("complete_source_payload")).size());
        assertEquals(Set.of("chunk","phase","ligate","sample","stats","concordance","snparray"),object(one.get("executables")).keySet());
        assertEquals(Set.of("chunk","split_reference","phase","ligate","concordance"),object(two.get("executables")).keySet());
        long total=0;
        for(var profile:List.of(one,two)) {
            var license=object(profile.get("license"));byte[] raw=GlimpseRuntime.asset(text(license.get("file")));
            assertEquals(fingerprint(license,4000000),new Pin(raw.length,sha(raw)));
            for(Object row:object(profile.get("executables")).values())total+=fingerprint(row,16000000).bytes();
            assertEquals(Boolean.FALSE,profile.get("binary_source_build_reproduced"));
        }
        assertEquals(97611272,total);
    }
    @Test void unselectedEditionIsUnavailableWithoutAutomaticSubstitution() {
        for(String value:List.of("1.1","2","2.0.0","latest","1.1.1 "))
            assertThrows(NextflowProcess.Unavailable.class,()->GlimpseRuntime.profile(value));
    }
    @Test void missingPackagedAssetAndTraversalAreRefused() {
        assertThrows(IOException.class,()->GlimpseRuntime.asset("missing.py"));
        assertThrows(IOException.class,()->GlimpseRuntime.asset("../PROFILES.json"));
    }
    @Test void acceptsStructurallyCompleteStaticElfOnly()throws Exception {
        assertDoesNotThrow(()->GlimpseRuntime.elf(elf()));
    }
    @Test void dynamicInterpreterCannotPassAsQualifiedStaticElf() {
        byte[] raw=elf();ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN).putInt(64,3);
        assertThrows(IOException.class,()->GlimpseRuntime.elf(raw));
    }
    @Test void wrongArchitectureEndiannessAndClassAreRefused() {
        for(int offset:new int[]{0,4,5,16,18}) {
            byte[] raw=elf();raw[offset]=0;
            assertThrows(IOException.class,()->GlimpseRuntime.elf(raw));
        }
    }
    @Test void truncatedOrOverflowedProgramTablesAreRefused() {
        for(long offset:new long[]{0,119,Long.MAX_VALUE,-1}) {
            byte[] raw=elf();ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN).putLong(32,offset);
            assertThrows(IOException.class,()->GlimpseRuntime.elf(raw));
        }
        assertThrows(IOException.class,()->GlimpseRuntime.elf(new byte[63]));
        byte[] raw=elf();ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN).putShort(56,(short)101);
        assertThrows(IOException.class,()->GlimpseRuntime.elf(raw));
    }
    @Test void unsupportedOperatingSystemProducesExplicitUnavailable() {
        // Do not mutate JVM-global platform properties or emulate successful
        // Linux execution. Genuine Linux binding controls are separate.
        if(!System.getProperty("os.name").equals("Linux"))
            assertThrows(NextflowProcess.Unavailable.class,GlimpseRuntime::requireHost);
        else {
            try { GlimpseRuntime.requireHost(); }
            catch(IOException unavailable) { assertInstanceOf(NextflowProcess.Unavailable.class,unavailable); }
        }
    }
}

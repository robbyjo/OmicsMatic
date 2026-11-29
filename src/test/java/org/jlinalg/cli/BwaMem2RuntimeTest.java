/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class BwaMem2RuntimeTest {
    @Test void completeOfficialReleasesHaveDistinctPayloadsDespiteTheSameOriginalBanner()throws Exception {
        var a=BwaMem2Runtime.version("2.2.1");var b=BwaMem2Runtime.version("2.3");assertEquals(10,a.files().size());assertEquals(10,b.files().size());assertEquals("2.2.1",a.banner());assertEquals(a.banner(),b.banner());assertNotEquals(a.sourceCommit(),b.sourceCommit());
        for(String name:a.files().keySet())if(name.startsWith("bwa-mem2"))assertNotEquals(a.files().get(name).pin(),b.files().get(name).pin());assertNotNull(b.warning());assertNull(a.warning());
    }
    @Test void unsupportedReleaseNeverFallsBackToBannerCompatibleArtifact() {
        for(String version:java.util.List.of("2.3 ","v2.3","2.2","0.7.19"))assertThrows(NextflowProcess.Unavailable.class,()->BwaMem2Runtime.version(version));
    }
}

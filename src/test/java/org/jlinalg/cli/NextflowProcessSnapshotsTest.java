/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.nio.file.NoSuchFileException;
import java.nio.file.AccessDeniedException;
import java.util.concurrent.atomic.AtomicInteger;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class NextflowProcessSnapshotsTest {
    private static String stat(String state,long start) {
        String[] fields=new String[20];Arrays.fill(fields,"0");fields[0]=state;
        fields[1]="12";fields[2]="34";fields[3]="34";fields[19]=Long.toString(start);
        return "123 (name with ) parentheses) "+String.join(" ",fields);
    }
    @Test void liveMetricsAreBoundToTheSameProcessStartTime()throws Exception {
        var sample=NextflowProcess.sampleSnapshots(123,stat("R",100),"VmRSS:\t12 kB\nThreads:\t3\n",stat("S",100));
        assertNotNull(sample);assertEquals(12288,sample.rssBytes());assertEquals(3,sample.threads());
        assertEquals(100,sample.identity().startTicks());assertEquals("S",sample.identity().state());
    }
    @Test void terminalTransitionDoesNotRequireVanishedLiveMetrics()throws Exception {
        for(String state:new String[]{"Z","X"}) {
            var sample=NextflowProcess.sampleSnapshots(123,stat("R",100),"Threads:\t0\n",stat(state,100));
            assertNotNull(sample);assertEquals(state,sample.identity().state());assertEquals(0,sample.rssBytes());assertEquals(0,sample.threads());
        }
    }
    @Test void AlreadyTerminalSnapshotHasNoLiveResourcePopulation()throws Exception {
        var sample=NextflowProcess.sampleSnapshots(123,stat("Z",100),"",stat("Z",100));
        assertEquals(0,sample.threads());assertEquals(0,sample.rssBytes());
    }
    @Test void pidReuseNeverAttachesOldMetricsToTheNewProcess()throws Exception {
        assertNull(NextflowProcess.sampleSnapshots(123,stat("R",100),"deliberately unavailable",stat("R",101)));
    }
    @Test void invalidLiveThreadMetricsStillFail() {
        for(String status:new String[]{"","Threads:\t0\n","Threads:\t-1\n"})
            assertThrows(IOException.class,()->NextflowProcess.sampleSnapshots(123,stat("R",100),status,stat("S",100)));
    }
    @Test void invalidLiveRssAndIdentityStillFail() {
        for(String status:new String[]{"Threads: 1\nVmRSS: 1 MB\n","Threads: 1\nVmRSS: -1 kB\n","Threads: 1\nVmRSS: 9223372036854775807 kB\n"})
            assertThrows(IOException.class,()->NextflowProcess.sampleSnapshots(123,stat("R",100),status,stat("R",100)));
        assertThrows(IOException.class,()->NextflowProcess.sampleSnapshots(123,"incomplete","Threads: 1",stat("R",100)));
    }
    @Test void procfsEsrchRequiresIndependentTerminalEvidence()throws Exception {
        var reads=new AtomicInteger();var sample=NextflowProcess.sample(123,(path,maximum)->{
            int call=reads.incrementAndGet();if(call==1)return stat("R",100);
            if(call==2)throw new IOException("No such process");return stat("Z",100);
        });
        assertNotNull(sample);assertEquals("Z",sample.identity().state());assertEquals(0,sample.threads());assertEquals(3,reads.get());
    }
    @Test void vanishedOrReusedIdentityAfterProcfsErrorDoesNotClaimTheOldTask()throws Exception {
        for(boolean reused:new boolean[]{false,true}) {
            var reads=new AtomicInteger();assertNull(NextflowProcess.sample(123,(path,maximum)->{
                int call=reads.incrementAndGet();if(call==1)return stat("R",100);
                if(call==2)throw new IOException("No such process");
                if(reused)return stat("R",101);throw new NoSuchFileException(path.toString());
            }));
        }
    }
    @Test void liveUnreadableProcessStillFailsInsteadOfClaimingZeroResources() {
        var reads=new AtomicInteger();var failure=assertThrows(IOException.class,()->NextflowProcess.sample(123,(path,maximum)->{
            if(reads.incrementAndGet()==2)throw new AccessDeniedException(path.toString());return stat("R",100);
        }));
        assertInstanceOf(AccessDeniedException.class,failure.getCause());assertEquals(3,reads.get());
    }
}

/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.workflow;

import java.io.IOException;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class LinuxProcessSnapshotTest {
    private static final long PID = 3283453L;
    private static final long START = 164430716L;
    private static final String STATUS = "State:\tZ (zombie)\nTgid:\t3283453\nPid:\t3283453\nThreads:\t1\n";
    private static final String BEFORE = stat("Z", 2949265, PID, PID, 1, START);
    private static final String AFTER = stat("X", 0, -1, -1, 0, START);

    private static String stat(String state, long ppid, long group, long session, int threads, long start) {
        String[] fields = new String[20];
        Arrays.fill(fields, "0");
        fields[0] = state;
        fields[1] = Long.toString(ppid);
        fields[2] = Long.toString(group);
        fields[3] = Long.toString(session);
        fields[17] = Integer.toString(threads);
        fields[19] = Long.toString(start);
        return PID + " (R worker) " + String.join(" ", fields) + "\n";
    }

    @Test void retainsWitnessedExitWithNoLiveMetrics() throws IOException {
        var exited = LinuxProcessSnapshot.reconcile(PID, BEFORE, STATUS, AFTER);
        assertEquals(new LinuxProcessSnapshot.Identity(PID, START, 2949265, PID, PID, "X"), exited.identity());
        assertTrue(exited.exitRace());
        assertFalse(exited.liveMetrics());
        assertEquals(0, exited.rssBytes());
        assertEquals(0, exited.threads());
        assertEquals(BEFORE, exited.initialStat());
        assertEquals(STATUS, exited.status());
        assertEquals(AFTER, exited.finalStat());
    }

    @Test void requiresCorroboratingSingleThreadedTerminalGroup() {
        for (String status : new String[]{STATUS.replace("Threads:\t1", "Threads:\t2"),
                STATUS.replace("Z (zombie)", "R (running)"), STATUS.replace("Threads:\t1", "Threads:\t-1")}) {
            assertThrows(IOException.class, () -> LinuxProcessSnapshot.reconcile(PID, BEFORE, status, AFTER));
        }
        assertThrows(IOException.class, () -> LinuxProcessSnapshot.reconcile(PID,
            stat("S", 2949265, PID, PID, 1, START), STATUS, AFTER));
    }

    @Test void refusesNegativeIdsOutsideTheExactKernelTeardownTuple() {
        for (String malformed : new String[]{stat("R", 0, -1, -1, 0, START), stat("Z", 0, -1, -1, 0, START),
                stat("X", 1, -1, -1, 0, START), stat("X", 0, -1, -1, 1, START),
                stat("X", 0, 1, -1, 0, START), stat("X", 0, -2, -1, 0, START)}) {
            assertThrows(IOException.class, () -> LinuxProcessSnapshot.reconcile(PID, BEFORE, STATUS, malformed));
        }
    }

    @Test void refusesUnwitnessedPersistentOrReusedOwnership() {
        assertThrows(IOException.class, () -> LinuxProcessSnapshot.reconcile(PID, AFTER, STATUS, AFTER));
        assertThrows(IOException.class, () -> LinuxProcessSnapshot.reconcile(PID, BEFORE, STATUS,
            stat("X", 0, -1, -1, 0, START + 1)));
        assertThrows(IOException.class, () -> LinuxProcessSnapshot.reconcile(PID, BEFORE,
            STATUS.replace("Tgid:\t3283453", "Tgid:\t44"), AFTER));
        assertThrows(IOException.class, () -> LinuxProcessSnapshot.reconcile(PID, BEFORE,
            STATUS.replace("Pid:\t3283453", "Pid:\t44"), AFTER));
    }

    @Test void preservesOrdinaryLiveAndZombieObservations() throws IOException {
        String live = stat("S", 2949265, PID, PID, 2, START);
        String status = STATUS.replace("Z (zombie)", "S (sleeping)").replace("Threads:\t1", "Threads:\t2\nVmRSS:\t4 kB");
        var running = LinuxProcessSnapshot.reconcile(PID, live, status, live);
        assertTrue(running.liveMetrics());
        assertEquals(4096, running.rssBytes());
        assertEquals(2, running.threads());
        var zombie = LinuxProcessSnapshot.reconcile(PID, BEFORE, STATUS, BEFORE);
        assertFalse(zombie.liveMetrics());
        assertFalse(zombie.exitRace());
    }
}

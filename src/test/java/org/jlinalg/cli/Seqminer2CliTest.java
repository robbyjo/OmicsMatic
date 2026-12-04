/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class Seqminer2CliTest {
    @Test void usesGtAndPreservesUpstreamMissingCalls() throws Exception {
        assertEquals(0,Seqminer2Cli.hardCall("0/0:1.78","1:75"));
        assertEquals(1,Seqminer2Cli.hardCall("1|0:0.02","1:75"));
        assertEquals(1,Seqminer2Cli.hardCall("1","1:75"));
        assertEquals(2,Seqminer2Cli.hardCall("1/1","1:75"));
        for (String missing : new String[]{".","./.","1|.",".|0"}) {
            assertEquals(-9,Seqminer2Cli.hardCall(missing,"1:75"));
        }
        for (String unsupported : new String[]{"0/2","1/1/1","1X0",""}) {
            assertThrows(IOException.class,()->Seqminer2Cli.hardCall(unsupported,"1:75"));
        }
    }
}

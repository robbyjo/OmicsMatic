/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.network.PyWgcnaNetwork;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import static org.junit.jupiter.api.Assertions.*;

class PyWgcnaNetworkTest {
    @TempDir Path temp;

    @Test void overlapUsesZeroDiagonalAndBothDenominators() {
        double[][] expression = {{-1,-1,-2},{1,-1,0},{-1,1,0},{1,1,2}};
        var minimum = PyWgcnaNetwork.calculate(expression,2,PyWgcnaNetwork.Network.UNSIGNED,
                PyWgcnaNetwork.Tom.UNSIGNED,PyWgcnaNetwork.Denominator.MIN);
        var mean = PyWgcnaNetwork.calculate(expression,2,PyWgcnaNetwork.Network.UNSIGNED,
                PyWgcnaNetwork.Tom.SIGNED,PyWgcnaNetwork.Denominator.MEAN);
        assertArrayEquals(new double[]{0.5,0.5,1},minimum.connectivity(),1e-12);
        assertEquals(1,minimum.adjacency()[0],1e-12);
        assertEquals(0.5,minimum.adjacency()[2],1e-12);
        assertEquals(1.0 / 6,minimum.overlap()[1],1e-12);
        assertEquals(0.5,minimum.overlap()[2],1e-12);
        assertEquals(0.4,mean.overlap()[2],1e-12);
        assertEquals(1,mean.overlap()[8]);
    }

    @Test void undefinedEdgesAndAnticorrelationFollowTheSource() {
        double[][] x = {{1,3,7,0},{2,2,7,Double.NaN},{3,1,7,9}};
        var network = PyWgcnaNetwork.calculate(x,2,PyWgcnaNetwork.Network.SIGNED_HYBRID,
                PyWgcnaNetwork.Tom.SIGNED,PyWgcnaNetwork.Denominator.MIN);
        assertEquals(2,network.undefinedGenes());
        assertEquals(12,network.undefinedAdjacencies());
        assertTrue(Double.isNaN(network.adjacency()[2]));
        assertEquals(0,network.adjacency()[1]);
        assertEquals(0,network.overlap()[2]);
        assertEquals(1,network.overlap()[10]);
        var signed = PyWgcnaNetwork.calculate(x,0,PyWgcnaNetwork.Network.SIGNED,
                PyWgcnaNetwork.Tom.SIGNED,PyWgcnaNetwork.Denominator.MIN);
        for (double edge : signed.adjacency()) assertEquals(1,edge);
        for (double value : signed.overlap()) assertEquals(1,value,1e-12);
    }

    @Test void cliPreservesCaseAndReportsUnavailableOrInvalidInput() throws Exception {
        Path input = temp.resolve("expression.tsv");
        Files.writeString(input,"sample\tGENE\tGene\tconstant\nNA\t1\t2\t7\n01\t2\t0\t7\nmouse\t3\t1\t7\n");
        Path ok = temp.resolve("ok");
        assertEquals(0,run(input,ok));
        assertEquals("gene\tGENE\tGene\tconstant", Files.readAllLines(ok.resolve("tom.tsv")).get(0));
        assertTrue(Files.readString(ok.resolve("WARNINGS.md")).contains("undefined Pearson"));
        Path missing = temp.resolve("missing");
        assertEquals(3,run(temp.resolve("absent"),missing));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
        Files.writeString(input,"sample\tg1\tg2\n01\t1\t3\n01\t2\t4\n");
        Path repeated = temp.resolve("repeated");
        assertEquals(2,run(input,repeated));
        assertTrue(Files.readString(repeated.resolve("WARNINGS.md")).contains("duplicate sample"));
        assertFalse(Files.exists(repeated.resolve("tom.tsv")));
    }

    private int run(Path expression,Path output) {
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return PyWgcnaCli.run(new String[]{"network","--expression",expression.toString(),"--power","2",
                    "--out",output.toString()},log,log);
        }
    }
}

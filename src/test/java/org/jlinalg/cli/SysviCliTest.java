/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SysviCliTest {
    @TempDir Path root;
    final ByteArrayOutputStream text = new ByteArrayOutputStream();

    private int call(String... args) {
        try (var s = new PrintStream(text)) { return SysviCli.run(args, s, s); }
    }

    @Test void missingH5adYieldsActionableSkip() throws Exception {
        Path dest = root.resolve("skip");
        assertEquals(3, call("fit","--input",root.resolve("absent.h5ad").toString(),"--out",dest.toString(),"--batch-key","system"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("--input"));
        assertFalse(Files.exists(dest.resolve("latent.tsv")));
    }

    @Test void missingPythonAndIncompleteCheckpointsSkip() throws Exception {
        Path input = Files.writeString(root.resolve("expression.h5ad"),"fixture");
        Path py = root.resolve("absent-interpreter");
        Path fit = root.resolve("fit");
        assertEquals(3, call("fit","--input",input.toString(),"--out",fit.toString(),"--batch-key","system","--python",py.toString()));
        assertTrue(Files.readString(fit.resolve("WARNINGS.md")).contains("SYSVI_PYTHON"));
        assertFalse(Files.exists(fit.resolve("model")));
        Path apply = root.resolve("apply");
        assertEquals(3, call("embed","--input",input.toString(),"--model",fit.resolve("model").toString(),"--out",apply.toString()));
        assertTrue(Files.readString(apply.resolve("WARNINGS.md")).contains("model.pt"));
        assertFalse(Files.exists(apply.resolve("latent.tsv")));
    }

    @Test void documentsTrainingAndRejectsWrongOperation() {
        assertEquals(0, call("fit","--help","--no-config","--no-log"));
        assertTrue(text.toString().contains("--cycle-weight"));
        assertEquals(2, call("unknown"));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DoradoModelsTest {
    @TempDir Path root;

    private Path model(String name) throws IOException {
        Path dir = Files.createDirectory(root.resolve(name));
        Files.writeString(dir.resolve("config.toml"), "[model]\n");
        return dir;
    }

    private void rejected() {
        IOException error = assertThrows(IOException.class, () -> DoradoModels.check(root));
        assertFalse(error instanceof NoSuchFileException);
    }

    @Test void sortedRawBytesAndFinalLf() throws IOException {
        Path dir = model(DoradoModels.BASE);
        Files.write(dir.resolve("A2.tensor"), new byte[]{0, -1, 127, -128});
        Files.writeString(dir.resolve("A10.tensor"), "A\r\n");
        // Independent hashlib result. Lexicographic order is A10, A2, config.
        assertEquals("5d116eba35333b4864b29f9f8c172e312afea2f6c87dc83d3d4e2aa2dfdf8e3e",
                DoradoModels.fingerprint(dir));
    }

    @Test void fingerprintIncludesNamesContentsAndExtraFiles() throws IOException {
        Path dir = model(DoradoModels.MOD);
        Path file = Files.writeString(dir.resolve("a.tensor"), "x");
        String original = DoradoModels.fingerprint(dir);
        Files.writeString(file, "y");
        assertNotEquals(original, DoradoModels.fingerprint(dir));
        Files.writeString(file, "x");
        Files.move(file, dir.resolve("b.tensor"));
        assertNotEquals(original, DoradoModels.fingerprint(dir));
        String renamed = DoradoModels.fingerprint(dir);
        Files.createFile(dir.resolve("extra"));
        assertNotEquals(renamed, DoradoModels.fingerprint(dir));
    }

    @Test void missingDirectoriesAndConfigAreUnavailable() throws IOException {
        assertThrows(NoSuchFileException.class, () -> DoradoModels.check(root.resolve("missing")));
        assertThrows(NoSuchFileException.class, () -> DoradoModels.check(root));
        model(DoradoModels.BASE);
        assertThrows(NoSuchFileException.class, () -> DoradoModels.check(root));
        Files.createDirectory(root.resolve(DoradoModels.MOD));
        assertThrows(NoSuchFileException.class, () -> DoradoModels.check(root));
    }

    @Test void partialModelIsInvalidEvenWithBothConfigs() throws IOException {
        model(DoradoModels.BASE);
        model(DoradoModels.MOD);
        IOException error = assertThrows(IOException.class, () -> DoradoModels.check(root));
        assertTrue(error.getMessage().contains("158 files"));
    }

    @Test void countAloneCannotAuthenticateModel() throws IOException {
        Path base = model(DoradoModels.BASE);
        model(DoradoModels.MOD);
        for (int i = 1; i < 158; i++) Files.createFile(base.resolve(i + ".tensor"));
        IOException error = assertThrows(IOException.class, () -> DoradoModels.check(root));
        assertTrue(error.getMessage().contains("contents"));
    }

    @Test void regularFileInPlaceOfDirectoryIsInvalid() throws IOException {
        Files.createFile(root.resolve(DoradoModels.BASE));
        rejected();
    }

    @Test void directoryInPlaceOfConfigIsInvalid() throws IOException {
        Path base = Files.createDirectory(root.resolve(DoradoModels.BASE));
        Files.createDirectory(base.resolve("config.toml"));
        rejected();
    }

    @Test void noNestedOrHiddenEntries() throws IOException {
        Path base = model(DoradoModels.BASE);
        Files.createDirectory(base.resolve("nested"));
        assertThrows(IOException.class, () -> DoradoModels.fingerprint(base));
        Path mod = model(DoradoModels.MOD);
        Files.createFile(mod.resolve(".extra"));
        assertThrows(IOException.class, () -> DoradoModels.fingerprint(mod));
    }
}

/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;
class HicProRuntimeTest {
    @Test void originalSourceAndCompleteDependencyFamiliesArePinned()throws Exception {
        var lock=HicProRuntime.lock();assertEquals("3.1.0",lock.get("version"));assertEquals("de77ff9cc9dd927989e661f74454aeac24a61791",lock.get("source_commit"));assertEquals(109,object(lock.get("original_source_files")).size());assertEquals(15,list(lock.get("direct_original_specs")).size());var packages=object(lock.get("conda_packages"));assertEquals(259,object(packages.get("dependencies")).size());assertEquals(4,object(packages.get("build-helpers")).size());
    }
    @Test void rawOriginalClassifierEditionsAreNotAliased()throws Exception {
        var files=object(HicProRuntime.lock().get("original_source_files"));assertEquals("8cba3703008dffff50b02e9fbf599790a293820cac18fcf593028ab8bc8dc729",object(files.get("scripts/mapped_2hic_fragments.py")).get("sha256"));assertEquals("9a5dcb4a4fb274fc85bb510178fb95ffa478d6c0d72d80ca1c16d39afa948527",object(files.get("scripts/mapped_2hic_dnase.py")).get("sha256"));assertEquals("120000",object(files.get("doc/themes/paris/logos")).get("git_mode"));
    }
    @Test void completeInstalledFamilyHasNoToyOrPartialProfile()throws Exception {
        var population=object(HicProRuntime.lock().get("installed_population"));assertEquals(42513,integer(population.get("regular_files"),1,150000));assertEquals(1663,integer(population.get("symbolic_links"),0,150000));assertEquals(4498,integer(population.get("directories"),0,150000));assertEquals("a14610b28136949747c8c3dcfc00fe6f19d5553c9653d8442f45395a07ce12a5",population.get("sha256"));
    }
    @Test void absentOriginalRuntimeIsUnavailableWithoutInstallation(){assertThrows(NextflowProcess.Unavailable.class,()->HicProRuntime.open(Path.of("build/no-automatic-hicpro-install"),Path.of("build/no-automatic-hicpro-report"),()->{}));}
}

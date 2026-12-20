// SPDX-License-Identifier: GPL-3.0-or-later
// Independent test driver for the Cox et al. 2011 supplement, doi:10.1021/pr101065j.s002.
// Compile against the privately built Andromeda2011.dll. No spectrum or database is read.
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Reflection;
using System.Text;

internal static class Compare {
    const string Header = "case_id\tn\tk\tneutral_mass\tnonlabel_modifications\tmissed_cleavages\tconsecutive";
    static readonly CultureInfo Invariant = CultureInfo.InvariantCulture;

    static MethodInfo Method(string name, params Type[] types) {
        var method = typeof(Ms.Pscore).GetMethod(name, BindingFlags.NonPublic | BindingFlags.Static,
                                                  null, types, null);
        if (method == null) throw new MissingMethodException(name);
        return method;
    }

    static int Integer(string value) {
        return int.Parse(value, NumberStyles.None, Invariant);
    }

    static string Evaluate(MethodInfo method, params object[] arguments) {
        return ((double)method.Invoke(null, arguments)).ToString("R", Invariant);
    }

    static void Main(string[] args) {
        if (args.Length != 2) throw new ArgumentException("Compare.exe cases.tsv expected.tsv");
        var input = File.ReadAllLines(args[0], Encoding.UTF8);
        if (input.Length < 2 || input[0] != Header) throw new InvalidDataException("Expected " + Header);
        if (!Ms.Pscore.pvalue || Ms.Pscore.minTopx != 2)
            throw new InvalidOperationException("Expected the published scoring defaults.");
        Type i = typeof(int), a = typeof(int[]), d = typeof(double), b = typeof(bool);
        var raw = Method("ScoreFuncImpl", i, i, i);
        var adjusted = Method("ScoreFunc", i, i, i, d, i, i, b);
        var best = Method("ScoreFunc", a, a, d, i, i, b);
        var ids = new HashSet<string>();
        var output = new List<string> { "case_id\tq\tn\tk\traw_score\tcorrected_score\teligible\tbest_score" };
        for (int line = 1; line < input.Length; line++) {
            string[] row = input[line].Split('\t');
            if (row.Length != 7 || string.IsNullOrWhiteSpace(row[0]) || !ids.Add(row[0]))
                throw new InvalidDataException("Invalid case at line " + (line + 1));
            int[] n = Array.ConvertAll(row[1].Split(','), Integer);
            int[] k = Array.ConvertAll(row[2].Split(','), Integer);
            double mass = double.Parse(row[3], NumberStyles.Float, Invariant);
            int modifications = Integer(row[4]), cleavages = Integer(row[5]);
            bool consecutive = bool.Parse(row[6]);
            if (n.Length != k.Length || !(mass > 0) || double.IsInfinity(mass))
                throw new InvalidDataException("Invalid vectors or mass for " + row[0]);
            for (int j = 0; j < n.Length; j++)
                if (k[j] > n[j]) throw new InvalidDataException("Invalid match count for " + row[0]);
            string max = Evaluate(best, n, k, mass, modifications, cleavages, consecutive);
            for (int j = 0; j < n.Length; j++) {
                int q = j + 1;
                bool eligible = q >= Ms.Pscore.minTopx || q == n.Length;
                output.Add(string.Join("\t", row[0], q.ToString(Invariant), n[j].ToString(Invariant),
                    k[j].ToString(Invariant), Evaluate(raw, n[j], k[j], q),
                    Evaluate(adjusted, n[j], k[j], q, mass, modifications, cleavages, consecutive),
                    eligible ? "true" : "false", max));
            }
        }
        using (var stream = new FileStream(args[1], FileMode.CreateNew, FileAccess.Write))
        using (var writer = new StreamWriter(stream, new UTF8Encoding(false))) {
            writer.NewLine = "\n";
            foreach (string row in output) writer.WriteLine(row);
        }
    }
}

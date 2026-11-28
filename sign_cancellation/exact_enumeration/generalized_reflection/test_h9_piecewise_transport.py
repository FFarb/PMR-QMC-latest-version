import unittest

from h9_piecewise_transport import (
    b_automaton_counts,
    decode_edge_codes,
    exact_paths_for_start,
    find_transport,
    make_model,
    path_sign,
)


class H9TransportTests(unittest.TestCase):
    def test_dihedral_phase_and_edge_identities(self):
        for length, nf in ((4, 2), (6, 2), (6, 4), (8, 4)):
            with self.subTest(length=length, nf=nf):
                model = make_model(length, nf)
                self.assertEqual(model.cocycle_failures, [])
                self.assertEqual(model.edge_transport_failures, [])
                self.assertEqual(model.energy_failures, [])

    def test_l8_n4_q8_spotlight_coverage(self):
        model = make_model(8, 4)
        start_mask = sum((c == "1") << i for i, c in enumerate("11110000"))
        start = model.states.index(start_mask)
        paths = exact_paths_for_start(model, start, 8)
        negative = [(trace, edges) for trace, edges in paths if path_sign(edges) < 0]
        self.assertEqual(len(paths), 1720)
        self.assertEqual(len(negative), 40)

        covered = 0
        for _, edges in negative:
            witness = find_transport(model, start, edges)
            if witness is not None:
                covered += 1
                self.assertEqual(witness["source_sign"], -1)
                self.assertEqual(witness["partner_sign"], 1)
                self.assertEqual(witness["energy_multiset_preserved"], True)
                self.assertTrue(witness["partner_trace"][0] == witness["partner_trace"][-1])
        self.assertEqual(covered, 24)

        rows, _, _ = b_automaton_counts(model, start, 8, 100000)
        codes = next(row["_covered_negative_example"] for row in rows
                     if row["q"] == 8)
        self.assertIsNotNone(codes)
        _, representative_edges = decode_edge_codes(model, start, codes)
        self.assertLess(path_sign(representative_edges), 0)
        self.assertIsNotNone(find_transport(model, start, representative_edges))


if __name__ == "__main__":
    unittest.main()

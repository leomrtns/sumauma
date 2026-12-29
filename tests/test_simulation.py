"""Validate event histories and analytical CTMC/indel limits independently."""
from dataclasses import replace
from math import exp, sqrt
from statistics import mean, stdev
from pathlib import Path
import tempfile
import unittest

from sumauma.simulation import StateModel, LengthModel, simulate, Site


class SimulationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            simulate('(a:0,b:0);', root_length=1)
        except NotImplementedError:
            raise unittest.SkipTest('Newick component omitted')

    def test_zero_and_mask(self):
        args = dict(tree='((a:0,b:.4):.2,c:0);',root='ACGTACGT',seed=22)
        first = simulate(**args)
        second = simulate(**args,missing_probability=1)
        self.assertEqual(first.events,second.events)
        self.assertEqual(first.nodes,second.nodes)
        self.assertEqual(first.order,second.order)
        self.assertEqual(first.sequences(),second.sequences())
        self.assertTrue(all(not row for row in second.sequences(observed=True).values()))
        self.assertTrue(all(x is None for row in second.alignment(observed=True).values() for x in row))
        self.assertEqual(''.join(first.sequences()['c']), 'ACGTACGT')
        self.assertEqual(first,simulate(**args))

    def test_replay(self):
        result = simulate('((a:.8,b:1.2):.6,c:.7);',root_length=30,seed=23,
                          insertion_rate=.5,deletion_rate=.4)
        self.assertEqual({e.kind for e in result.events},{'S','I','D'})
        by_branch = {}
        for event in result.events:
            by_branch.setdefault(event.node,[]).append(event)
        for node,(parent,_,duration) in enumerate(result.tree):
            if parent < 0:
                continue
            state = list(result.nodes[parent])
            last_time = 0
            for event in by_branch.get(node,[]):
                self.assertGreater(event.time,last_time)
                self.assertLessEqual(event.time,duration)
                last_time = event.time
                if event.kind == 'S':
                    self.assertEqual(state[event.position],Site(event.sites[0],event.before[0]))
                    state[event.position] = Site(event.sites[0],event.after[0])
                elif event.kind == 'I':
                    state[event.position:event.position] = [Site(i,s) for i,s in zip(event.sites,event.after)]
                else:
                    start,stop = max(0,event.position),min(len(state),event.position+event.proposed_length)
                    self.assertEqual(tuple(s.identifier for s in state[start:stop]),event.sites)
                    self.assertEqual(tuple(s.state for s in state[start:stop]),event.before)
                    del state[start:stop]
            self.assertEqual(tuple(state),result.nodes[node])
        global_index = {identifier:i for i,identifier in enumerate(result.order)}
        for sites in result.nodes.values():
            indices = [global_index[s.identifier] for s in sites]
            self.assertEqual(indices,sorted(set(indices)))
        self.assertTrue(all(any(x is not None for x in column) for column in zip(*result.alignment().values())))

    def test_finite_ctmc(self):
        for alphabet,rate in [('ACGT',4/3),('ARNDCQEGHILKMFPSTWYV',20/19)]:
            model = StateModel.equal(alphabet)
            result = simulate('(a:.35,b:0);',root=[alphabet[0]]*12000,model=model,seed=424,
                              insertion_rate=0,deletion_rate=0)
            observed = sum(x != alphabet[0] for x in result.sequences()['a']) / 12000
            expected = (len(alphabet)-1)/len(alphabet)*(1-exp(-rate*.35))
            self.assertAlmostEqual(observed,expected,delta=5*sqrt(expected*(1-expected)/12000))
        # A nonreversible/non-unit-rate CTMC must retain its supplied time scale.
        model = StateModel(('low','high'),((-2,2),(1,-1)),(1,0))
        result = simulate('(a:.7,b:0);',root=['low']*12000,model=model,seed=98,insertion_rate=0,deletion_rate=0)
        self.assertAlmostEqual(result.sequences()['a'].count('high')/12000,2/3*(1-exp(-2.1)),delta=.02)
        numeric = replace(model,alphabet=(0,10))
        relabelled = simulate('(a:.7,b:0);',root=[0]*12000,model=numeric,seed=98,insertion_rate=0,deletion_rate=0)
        self.assertEqual(result.nodes,relabelled.nodes)

    def test_protein_transition_table(self):
        from sumauma import _native
        try:
            model=StateModel.protein('wag')
        except NotImplementedError:
            self.skipTest('protein models omitted')
        result=simulate('(a:.8,b:0);',model=model,root_length=40000,seed=87,
                        insertion_rate=0,deletion_rate=0)
        root=result.sequences()['b']
        tip=result.sequences()['a']
        indices={label:i for i,label in enumerate(model.alphabet)}
        observed=[[0]*20 for _ in range(20)]
        for a,b in zip(root,tip):
            observed[indices[a]][indices[b]]+=1
        joint,_=_native.protein_emissions('wag',.8)
        for i in range(20):
            for j in range(20):
                probability=joint[i][j]
                expected=40000*probability
                self.assertAlmostEqual(observed[i][j],expected,
                                       delta=6*sqrt(expected*(1-probability))+4)

    def test_indel_expectations(self):
        # The one-state model isolates indels from substitution proposals.
        model = StateModel.equal('A')
        lengths = LengthModel((.5,.25,.25))
        for insertion,deletion in ((.1,0),(0,.15),(.08,.08),(.12,.07)):
            values=[]
            survivors=[]
            for seed in range(360):
                result=simulate('(a:.8,b:0);',model=model,root_length=40,seed=seed,
                                insertion_rate=insertion,deletion_rate=deletion,insertion_lengths=lengths)
                tip=result.nodes[result.tips['a']]
                values.append(len(tip))
                survivors.append(sum(site.identifier < 40 for site in tip))
            birth,death=insertion*lengths.mean,deletion*lengths.mean
            drift=birth-death
            expected=40+birth*.8 if drift==0 else 40*exp(drift*.8)+birth*(exp(drift*.8)-1)/drift
            self.assertAlmostEqual(mean(values),expected,delta=max(.05,5*stdev(values)/sqrt(len(values))))
            survival=40*exp(-death*.8)
            self.assertAlmostEqual(mean(survivors),survival,delta=max(.05,5*stdev(survivors)/sqrt(len(values))))

    def test_empty_and_output(self):
        result=simulate('(a:.5,b:0);',root_length=0,insertion_rate=2,deletion_rate=0,seed=5)
        self.assertEqual(result.sequences()['b'],())
        self.assertGreater(len(result.sequences()['a']),0)
        with tempfile.TemporaryDirectory() as folder:
            output=Path(folder)/'simulation'
            result.write(output)
            self.assertTrue((output/'truth.json').is_file())
            with self.assertRaises(FileExistsError):
                result.write(output)

    def test_invalid(self):
        for tree in ('(a,b:.1);','(a:-1,b:.1);','(a:.1,a:.2);','[&U](a:.1,b:.2);','(a:.1,b:.2):1;'):
            with self.subTest(tree=tree),self.assertRaises(ValueError):
                simulate(tree)
        for options in (dict(insertion_rate=-1),dict(missing_probability=2),dict(seed=.2),
                        dict(root=['?']),dict(root_length=-1)):
            with self.assertRaises(ValueError):
                simulate('(a:.1,b:.2);',**options)
        with self.assertRaises(RuntimeError):
            simulate('(a:100,b:0);',max_events=1)
        with self.assertRaises(RuntimeError):
            simulate('(a:100,b:0);',max_sites=100,insertion_rate=10)
        with self.assertRaises(ValueError):
            StateModel((0,1),((-1,1),(1,-2)),(.5,.5))
        with self.assertRaises(ValueError):
            StateModel((0,1),((0,1e-200),(0,0)),(.5,.5))
        for values in ((.5,),(-.1,1.1),(),(float('nan'),)):
            with self.assertRaises(ValueError):
                LengthModel(values)


if __name__=='__main__':
    unittest.main()

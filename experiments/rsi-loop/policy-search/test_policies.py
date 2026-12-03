"""Mechanical checks using synthetic outcomes only."""
import json
import unittest

import numpy as np

from policies import EXPERTS, NAMES, PRIOR_SD, build_policy


X = np.array([[1, 1, 0], [1, 0, 0], [0, 0, 1], [0, 1, 0],
              [1, 0, 1], [0, 1, 1], [1, 1, 1], [1, 1, 0]], dtype=np.uint8)


class PolicyTests(unittest.TestCase):
    def test_seed_blinding_and_one_assay_per_arm(self):
        for name in NAMES:
            policy = build_policy(name, X, 32)
            policy.observe(0, 2.5)
            selected = policy.choose(range(1,len(X)))
            self.assertEqual(selected, policy.choose(reversed(range(1,len(X)))))
            with self.assertRaises(ValueError):
                policy.observe(0, 4)
            with self.assertRaises(ValueError):
                policy.observe(selected, np.nan)
            policy.observe(selected, -4)
            with self.assertRaises(ValueError):
                policy.choose([selected])

    def test_gain_or_loss_changes_greedy_choice(self):
        # Measuring the first fingerprint positively favours its duplicate.
        # An adverse result instead favours the completely dissimilar arm.
        for reward, expected in [(8, 7), (-8, 2)]:
            policy = build_policy("posterior_mean", X, 62)
            policy.observe(0, reward)
            self.assertEqual(policy.choose([1,2,7]), expected)

    def test_no_context_equals_uniform_tie_break(self):
        policies = [build_policy(n, X, 54) for n in ("uniform","no_context")]
        available = set(range(len(X)))
        while available:
            choices = [p.choose(available) for p in policies]
            self.assertEqual(choices[0],choices[1])
            available.remove(choices[0])
            for p in policies:
                p.observe(choices[0], choices[0]-4)

    def test_unchanged_five_neighbor_scores_include_ties(self):
        # For an all-zero target all weights vanish, so the mean is used.
        library=np.vstack([X.copy(),np.zeros((1,3),dtype=np.uint8)])
        policy = build_policy("knn5", library, 4)
        for j in range(6):
            policy.observe(j,j)
        self.assertAlmostEqual(policy._scores("knn5",[8])[0],2.5)
        vals=np.asarray([1,0.5,0,0.5,1/3,1/3])
        expected=(vals**2 @ np.arange(6))/(vals**2).sum()
        self.assertAlmostEqual(policy._scores("knn5",[7])[0],expected)

    def test_exp3_credit_and_frozen_mixture(self):
        for name in ("exp3","uniform_experts"):
            plus=build_policy(name, X, 123)
            minus=build_policy(name, X, 123)
            for p in (plus,minus):
                p.observe(0,2.)
            a=plus.choose(range(1,len(X)))
            self.assertEqual(a,minus.choose(range(1,len(X))))
            expert=plus.pending[1]
            plus.observe(a,20.)
            minus.observe(a,-20.)
            if name=="exp3":
                self.assertGreater(plus.expert_probabilities()[expert],minus.expert_probabilities()[expert])
            else:
                np.testing.assert_allclose(plus.expert_probabilities(),np.full(len(EXPERTS),.25))
            self.assertAlmostEqual(plus.rewards[-1],20.)

    def test_conditional_gaussian_and_joint_sampling(self):
        # Batch Gaussian conditioning with an independent reference observation.
        p=build_policy("thompson", X, 1773, X[[3]], [12])
        p.observe(4, -7)
        p.observe(1, 4)
        ref=X[[3,4,1]]
        def tan(x,y):
            both=np.logical_and(x[:,None,:],y[None,:,:]).sum(axis=2)
            return both/np.logical_or(x[:,None,:],y[None,:,:]).sum(axis=2)
        cross=tan(X,ref)
        gain=cross@np.linalg.inv(tan(ref,ref)+0.5*np.eye(len(ref)))
        mean=gain@np.array([12,-7,4])
        cov=tan(X,X)-gain@cross.T
        np.testing.assert_allclose(p.mean,mean,atol=1e-8)
        np.testing.assert_allclose(p.covariance,cov,atol=1e-8)
        draws=np.stack([p._thompson_draw() for _ in range(14000)])
        np.testing.assert_allclose(draws.mean(axis=0),mean,atol=.27)
        np.testing.assert_allclose(np.cov(draws.T)/PRIOR_SD**2,cov,atol=.029)

    def test_resume_pending_and_future_choices(self):
        for name in NAMES:
            original=build_policy(name,X,19,X[[1]],[2.6])
            original.observe(0,3.)
            first=original.choose(range(1,len(X)))
            original.observe(first,9.1)
            available=set(range(1,len(X)))-{first}
            original.choose(available)
            resume=build_policy(name,X,19999,X[[1]],[2.6])
            resume.restore(json.loads(json.dumps(original.checkpoint())))
            while available:
                a=original.choose(available)
                self.assertEqual(a,resume.choose(available))
                for p in (original,resume):
                    p.observe(a,a-5)
                available.remove(a)
            self.assertEqual(original.checkpoint(),resume.checkpoint())
            wrong=build_policy(name,X,19,X[[1]],[2.7])
            with self.assertRaises(ValueError):
                wrong.restore(original.checkpoint())


if __name__=="__main__":
    unittest.main()

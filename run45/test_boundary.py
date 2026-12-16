import unittest
import numpy as np
from boundary import inspect, TOL


class Tests(unittest.TestCase):
    def setUp(self):
        self.u = np.ones((9,8,8))
        self.w = np.zeros((3,9,8,8))

    def test_contract(self):
        self.u[1:-1] = 5
        self.w[:,1:-1] = 1
        result = inspect(self.u,self.w,8)
        self.assertEqual(len(result),8)
        self.assertFalse(any(r["alarm"] for r in result.values()))

    def test_limit(self):
        self.w[2,-1,3,7] = -TOL
        self.assertFalse(inspect(self.u,self.w,8)["outer.Wz"]["alarm"])
        self.w[2,-1,3,7] = np.nextafter(-TOL,-np.inf)
        self.assertEqual(inspect(self.u,self.w,8)["outer.Wz"]["count"],1)

    def test_cancellation(self):
        self.w[1,0,0,:2] = [1,-1]
        result = inspect(self.u,self.w,8)["inner.Wy"]
        self.assertEqual(result["signed_mean"],0)
        self.assertEqual(result["count"],2)

    def test_invalid(self):
        for u in (self.u[:-1], self.u.astype("f"), self.u*np.nan, self.u*0):
            with self.assertRaises(ValueError):
                inspect(u,self.w,8)


if __name__=="__main__":
    unittest.main()

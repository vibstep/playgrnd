//! The random number generators of the C++ standard library as libstdc++ (gcc 12) implements them, so that the
//! simulation and the self-test draw the same numbers as brk.cpp: `std::mt19937`, `std::mt19937_64`,
//! `std::generate_canonical<double, 53>` and `std::normal_distribution<double>` (Marsaglia's polar method, one value
//! kept for the next call).

pub trait Engine {
    /// `generate_canonical<double, 53>(engine)`
    fn canonical(&mut self) -> f64;
}

pub struct Mt19937 {
    s: [u32; 624],
    i: usize,
}
impl Mt19937 {
    pub fn new(seed: u32) -> Self {
        let mut s = [0u32; 624];
        s[0] = seed;
        for i in 1..624 {
            s[i] = 1812433253u32.wrapping_mul(s[i - 1] ^ (s[i - 1] >> 30)).wrapping_add(i as u32);
        }
        Mt19937 { s, i: 624 }
    }
    pub fn next_u32(&mut self) -> u32 {
        if self.i >= 624 {
            for k in 0..624 {
                let y = (self.s[k] & 0x8000_0000) | (self.s[(k + 1) % 624] & 0x7fff_ffff);
                self.s[k] = self.s[(k + 397) % 624] ^ (y >> 1) ^ if y & 1 != 0 { 0x9908_b0df } else { 0 };
            }
            self.i = 0;
        }
        let mut y = self.s[self.i];
        self.i += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }
}
impl Engine for Mt19937 {
    fn canonical(&mut self) -> f64 {
        // two 32-bit draws: (u1 + u2 2^32) / 2^64
        let u1 = self.next_u32() as f64;
        let u2 = self.next_u32() as f64;
        let r = (u1 + u2 * 4294967296.0) / 18446744073709551616.0;
        if r >= 1.0 {
            1.0 - f64::EPSILON / 2.0
        } else {
            r
        }
    }
}

pub struct Mt19937_64 {
    s: [u64; 312],
    i: usize,
}
impl Mt19937_64 {
    pub fn new(seed: u64) -> Self {
        let mut s = [0u64; 312];
        s[0] = seed;
        for i in 1..312 {
            s[i] = 6364136223846793005u64.wrapping_mul(s[i - 1] ^ (s[i - 1] >> 62)).wrapping_add(i as u64);
        }
        Mt19937_64 { s, i: 312 }
    }
    pub fn next_u64(&mut self) -> u64 {
        if self.i >= 312 {
            for k in 0..312 {
                let y = (self.s[k] & 0xFFFF_FFFF_8000_0000) | (self.s[(k + 1) % 312] & 0x7FFF_FFFF);
                self.s[k] = self.s[(k + 156) % 312] ^ (y >> 1) ^ if y & 1 != 0 { 0xB502_6F5A_A966_19E9 } else { 0 };
            }
            self.i = 0;
        }
        let mut y = self.s[self.i];
        self.i += 1;
        y ^= (y >> 29) & 0x5555_5555_5555_5555;
        y ^= (y << 17) & 0x71D6_7FFF_EDA6_0000;
        y ^= (y << 37) & 0xFFF7_EEE0_0000_0000;
        y ^= y >> 43;
        y
    }
}
impl Engine for Mt19937_64 {
    fn canonical(&mut self) -> f64 {
        let r = (self.next_u64() as f64) / 18446744073709551616.0;
        if r >= 1.0 {
            1.0 - f64::EPSILON / 2.0
        } else {
            r
        }
    }
}

/// `std::normal_distribution<double>` (mean 0, deviation 1)
#[derive(Default)]
pub struct Normal {
    saved: f64,
    have: bool,
}
impl Normal {
    pub fn new() -> Self {
        Normal { saved: 0.0, have: false }
    }
    pub fn draw<E: Engine>(&mut self, e: &mut E) -> f64 {
        if self.have {
            self.have = false;
            return self.saved;
        }
        let (mut x, mut y, mut r2);
        loop {
            x = 2.0 * e.canonical() - 1.0;
            y = 2.0 * e.canonical() - 1.0;
            // (the C++ binary is built with -march=native, where gcc contracts this sum into one fused operation)
            r2 = x.mul_add(x, y * y);
            if !(r2 > 1.0 || r2 == 0.0) {
                break;
            }
        }
        let mult = (-2.0 * r2.ln() / r2).sqrt();
        self.saved = x * mult;
        self.have = true;
        y * mult
    }
}

/// `Rng` of core.hpp: a 64-bit Mersenne twister with one normal distribution
pub struct Rng {
    pub e: Mt19937_64,
    pub norm: Normal,
}
impl Rng {
    pub fn new(seed: i32) -> Self {
        Rng { e: Mt19937_64::new(seed as i64 as u64), norm: Normal::new() }
    }
    // (the generator works in double whatever `Real` is, so that the sequence is the C++'s; the draws are then taken
    //  as `Real`)
    pub fn n(&mut self) -> crate::Real {
        self.norm.draw(&mut self.e) as crate::Real
    }
    pub fn uniform(&mut self, a: crate::Real, b: crate::Real) -> crate::Real {
        (a as f64 + (b as f64 - a as f64) * self.e.canonical()) as crate::Real
    }
    pub fn normal3(&mut self) -> crate::mat::V3 {
        let a = self.n();
        let b = self.n();
        let c = self.n();
        crate::mat::V3::new(a, b, c)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mersenne() {
        // the 10000th draws of the default-seeded engines, as the C++ standard requires
        let mut a = Mt19937::new(5489);
        let mut v = 0;
        for _ in 0..10000 {
            v = a.next_u32();
        }
        assert_eq!(v, 4123659995);
        let mut b = Mt19937_64::new(5489);
        let mut w = 0;
        for _ in 0..10000 {
            w = b.next_u64();
        }
        assert_eq!(w, 9981545732273789042);
    }
}

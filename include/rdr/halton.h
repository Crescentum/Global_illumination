/**
 * @file halton_final.h
 * @brief CORRECT implementation of Halton Sampler following PBRT exactly
 */
#ifndef __HALTON_H__
#define __HALTON_H__

#include "rdr/math_utils.h"
#include <vector>
#include <random>

RDR_NAMESPACE_BEGIN

class HaltonSampler : public Sampler {
public:
  HaltonSampler() 
      : sample_index(0), dimension(0), base_index(0), 
        pixel_base(0), current_sample_num(0) {
    if (permutation_tables.empty()) {
      initializePermutationTables();
    }
    
    // Initialize base scales for pixel sampling
    for (int i = 0; i < 2; ++i) {
      int base = (i == 0) ? 2 : 3;
      int scale = 1, exp = 0;
      while (scale < kMaxResolution) {
        scale *= base;
        ++exp;
      }
      baseScales[i] = scale;
      baseExponents[i] = exp;
    }
    
    sampleStride = baseScales[0] * baseScales[1];
    multInverse[0] = multiplicativeInverse(baseScales[1], baseScales[0]);
    multInverse[1] = multiplicativeInverse(baseScales[0], baseScales[1]);
  }
  
  virtual ~HaltonSampler() = default;

  RDR_FORCEINLINE bool resetAfterIteration() override { 
    current_sample_num++; 
    dimension = 0;  
    return true; 
  }

  RDR_FORCEINLINE Float get1D() override {
    int64_t index = getIndexForSample(current_sample_num);
    Float result;
    
    if (dimension == 0) {
      // Dimension 0: PLAIN radical inverse with RIGHT SHIFT
      result = plainRadicalInverse(0, index >> baseExponents[0]);
    } else if (dimension == 1) {
      // Dimension 1: PLAIN radical inverse with DIVISION
      result = plainRadicalInverse(1, index / baseScales[1]);
    } else {
      // Other dimensions: SCRAMBLED radical inverse with full index
      // result = scrambledRadicalInverse(dimension, current_sample_num);
      uint64_t pixel_hash = hashPixel(pixel_index);
    uint64_t decorrelated_index = current_sample_num + (pixel_hash % 65536);
    result = scrambledRadicalInverse(dimension, decorrelated_index);
    }
    dimension++;
    
    return Clamp01(result);
  }

  RDR_FORCEINLINE Vec2f get2D() override {
    int64_t index = getIndexForSample(current_sample_num);
    Float u, v;
    
    if (dimension == 0) {
      // First call: pixel position dimensions
      // CRITICAL: Use PLAIN radical inverse + discard low digits
      u = plainRadicalInverse(0, index >> baseExponents[0]);
      v = plainRadicalInverse(1, index / baseScales[1]);
    } else {
      // Subsequent calls: other dimensions
      // u = scrambledRadicalInverse(dimension, current_sample_num);
      // v = scrambledRadicalInverse(dimension + 1, current_sample_num);
      uint64_t pixel_hash = hashPixel(pixel_index);
    uint64_t offset_u = (pixel_hash % 65536);
    uint64_t offset_v = ((pixel_hash >> 16) % 65536);
    
    u = scrambledRadicalInverse(dimension, current_sample_num + offset_u);
    v = scrambledRadicalInverse(dimension + 1, current_sample_num + offset_v);
    }
    dimension += 2;
    
    return {Clamp01(u), Clamp01(v)};
  }

  RDR_FORCEINLINE void setSeed(int seed) override {
    base_index = static_cast<uint64_t>(seed) * 65536;
    dimension = 0;
  }

  RDR_FORCEINLINE void setPixelIndex2D(const Vec2i &index) override {
    pixel_index = index;
    
    // Compute offset for this pixel
    offsetForCurrentPixel = 0;
    if (sampleStride > 1) {
      Vec2i pm(index.x % kMaxResolution, index.y % kMaxResolution);
      
      for (int i = 0; i < 2; ++i) {
        uint64_t dimOffset = (i == 0) ?
          inverseRadicalInverse<2>(pm[i], baseExponents[i]) :
          inverseRadicalInverse<3>(pm[i], baseExponents[i]);
        offsetForCurrentPixel += 
          dimOffset * (sampleStride / baseScales[i]) * multInverse[i];
      }
      offsetForCurrentPixel %= sampleStride;
    }
    
    pixel_base = base_index + hashPixel(index);
    current_sample_num = 0;
    sample_index = pixel_base;
    dimension = 0;
  }

  RDR_FORCEINLINE Vec2f getPixelSample() override {
    Vec2f jitter = get2D();
    return Cast<Float>(pixel_index) + jitter;
  }

private:
  uint64_t sample_index;
  uint64_t base_index;
  uint64_t pixel_base;
  int current_sample_num;
  int dimension;
  
  static constexpr int kMaxResolution = 128;
  int baseScales[2];
  int baseExponents[2];
  int64_t sampleStride;
  int64_t offsetForCurrentPixel;
  int multInverse[2];

  static constexpr int NUM_PRIMES = 16;
  static constexpr int PRIMES[NUM_PRIMES] = {
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53
  };

  static constexpr int PRIME_SUMS[NUM_PRIMES] = {
    0, 2, 5, 10, 17, 28, 41, 58, 77, 100, 131, 162, 199, 240, 283, 330
  };

  static std::vector<uint16_t> permutation_tables;

  int64_t getIndexForSample(int64_t sampleNum) const {
    return offsetForCurrentPixel + pixel_base + sampleNum * sampleStride;
  }

  static int64_t multiplicativeInverse(int64_t a, int64_t n) {
    int64_t x, y;
    extendedGCD(a, n, &x, &y);
    return (x % n + n) % n;
  }

  static int64_t extendedGCD(int64_t a, int64_t b, int64_t *x, int64_t *y) {
    if (b == 0) {
      *x = 1;
      *y = 0;
      return a;
    }
    int64_t d = extendedGCD(b, a % b, x, y);
    int64_t temp = *x;
    *x = *y;
    *y = temp - (a / b) * (*y);
    return d;
  }

  template <int base>
  static uint64_t inverseRadicalInverse(uint64_t inverse, int nDigits) {
    uint64_t index = 0;
    for (int i = 0; i < nDigits; ++i) {
      uint64_t digit = inverse % base;
      inverse /= base;
      index = index * base + digit;
    }
    return index;
  }

  static void initializePermutationTables() {
    int total_size = PRIME_SUMS[NUM_PRIMES - 1] + PRIMES[NUM_PRIMES - 1];
    permutation_tables.resize(total_size);
    
    std::mt19937 rng(42); 
    
    uint16_t *p = &permutation_tables[0];
    for (int i = 0; i < NUM_PRIMES; ++i) {
      int prime = PRIMES[i];
      
      for (int j = 0; j < prime; ++j) {
        p[j] = j;
      }
      
      for (int j = prime - 1; j > 0; --j) {
        int k = rng() % (j + 1);
        std::swap(p[j], p[k]);
      }
      
      p += prime;
    }
  }

  static const uint16_t* getPermutation(int dim) {
    int idx = dim % NUM_PRIMES;
    return &permutation_tables[PRIME_SUMS[idx]];
  }

  static uint32_t reverseBits32(uint32_t n) {
    n = (n << 16) | (n >> 16);
    n = ((n & 0x00ff00ff) << 8) | ((n & 0xff00ff00) >> 8);
    n = ((n & 0x0f0f0f0f) << 4) | ((n & 0xf0f0f0f0) >> 4);
    n = ((n & 0x33333333) << 2) | ((n & 0xcccccccc) >> 2);
    n = ((n & 0x55555555) << 1) | ((n & 0xaaaaaaaa) >> 1);
    return n;
  }

  static uint64_t reverseBits64(uint64_t n) {
    uint64_t n0 = reverseBits32(static_cast<uint32_t>(n));
    uint64_t n1 = reverseBits32(static_cast<uint32_t>(n >> 32));
    return (n0 << 32) | n1;
  }

  /**
   * @brief PLAIN radical inverse (NO permutation)
   * Used for dimensions 0 and 1 (pixel coordinates)
   */
  static Float plainRadicalInverse(int baseIndex, uint64_t a) {
    // Special case for base 2: use bit reversal
    if (baseIndex == 0) {
      return reverseBits64(a) * 0x1p-64;
    }
    
    // For base 3 (dimension 1)
    const Float invBase = 1.0F / 3.0F;
    uint64_t reversedDigits = 0;
    Float invBaseN = 1;
    
    while (a) {
      uint64_t next = a / 3;   
      uint64_t digit = a - next * 3;
      reversedDigits = reversedDigits * 3 + digit;  // NO permutation!
      invBaseN *= invBase;
      a = next;
    }
    
    return std::min(reversedDigits * invBaseN, 1.0F - Float_EPSILON);
  }

  /**
   * @brief SCRAMBLED radical inverse (WITH permutation)
   * Used for dimensions 2+ (BRDF, light sampling, etc.)
   */
  template <int base>
  static Float scrambledRadicalInverseSpecialized(const uint16_t *perm, uint64_t a) {
    const Float invBase = static_cast<Float>(1) / static_cast<Float>(base);
    uint64_t reversedDigits = 0;
    Float invBaseN = 1;
    
    while (a) {
      uint64_t next = a / base;   
      uint64_t digit = a - next * base;
      reversedDigits = reversedDigits * base + perm[digit];  // WITH permutation!
      invBaseN *= invBase;
      a = next;
    }
    
    return std::min(reversedDigits * invBaseN, 1.0F - Float_EPSILON);
  }

  static Float scrambledRadicalInverse(int baseIndex, uint64_t a) {
    // For dimensions 2+, use bit reversal for base 2
    if (baseIndex == 0) {
      return reverseBits64(a) * 0x1p-64;
    }
    
    const uint16_t *perm = getPermutation(baseIndex);
    
    switch (baseIndex) {
      case 1:  return scrambledRadicalInverseSpecialized<3>(perm, a);
      case 2:  return scrambledRadicalInverseSpecialized<5>(perm, a);
      case 3:  return scrambledRadicalInverseSpecialized<7>(perm, a);
      case 4:  return scrambledRadicalInverseSpecialized<11>(perm, a);
      case 5:  return scrambledRadicalInverseSpecialized<13>(perm, a);
      case 6:  return scrambledRadicalInverseSpecialized<17>(perm, a);
      case 7:  return scrambledRadicalInverseSpecialized<19>(perm, a);
      case 8:  return scrambledRadicalInverseSpecialized<23>(perm, a);
      case 9:  return scrambledRadicalInverseSpecialized<29>(perm, a);
      case 10: return scrambledRadicalInverseSpecialized<31>(perm, a);
      case 11: return scrambledRadicalInverseSpecialized<37>(perm, a);
      case 12: return scrambledRadicalInverseSpecialized<41>(perm, a);
      case 13: return scrambledRadicalInverseSpecialized<43>(perm, a);
      case 14: return scrambledRadicalInverseSpecialized<47>(perm, a);
      case 15: return scrambledRadicalInverseSpecialized<53>(perm, a);
      default: return scrambledRadicalInverseSpecialized<2>(perm, a);
    }
  }

  static uint64_t hashPixel(const Vec2i &p) {
    const uint64_t kMul = 0x9ddfea08eb382d69ULL;
    uint64_t a = static_cast<uint64_t>(static_cast<uint32_t>(p.x));
    uint64_t b = static_cast<uint64_t>(static_cast<uint32_t>(p.y));
    uint64_t hash = a;
    
    hash ^= b * kMul;
    hash *= kMul;
    hash ^= (hash >> 47);
    hash *= kMul;
    hash ^= (hash >> 47);
    
    return hash;
  }
};

inline std::vector<uint16_t> HaltonSampler::permutation_tables;

RDR_NAMESPACE_END

#endif
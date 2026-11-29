#ifndef LMC_LMC_PRED_INCLUDE_FIXEDKEYCACHE_HPP_
#define LMC_LMC_PRED_INCLUDE_FIXEDKEYCACHE_HPP_
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace pred {
// A cache of the least recently used entries whose keys are byte strings of one length, set when it is made.
//
// Unlike LruCache with a hash value as key, an entry is found only if all bytes of its key agree, so two different
// keys never share a value. Keys, values and links are kept in arrays that are allocated once: looking up or adding
// an entry allocates nothing.
//
// Get() and Add() may be called from several threads.
template<class V>
class FixedKeyCache {
 public:
  // A capacity of zero gives a cache that never holds anything.
  FixedKeyCache(size_t capacity, size_t key_size);
  // True and the value if the key is there; the entry becomes the most recently used one.
  [[nodiscard]] bool Get(const uint8_t *key, V &value);
  // Adds the entry or replaces its value. If the cache is full the least recently used entry goes.
  void Add(const uint8_t *key, const V &value);
  [[nodiscard]] size_t Size() const;

 private:
  static constexpr uint32_t kNone = std::numeric_limits<uint32_t>::max();
  [[nodiscard]] uint64_t Hash(const uint8_t *key) const;
  // The slot of the key, or kNone.
  [[nodiscard]] uint32_t Find(const uint8_t *key, uint64_t hash) const;
  void Unlink(uint32_t slot);
  void PushFront(uint32_t slot);
  void RemoveFromBucket(uint32_t slot);

  size_t capacity_;
  size_t key_size_;
  size_t size_{0};
  std::vector<uint8_t> keys_;          // slot * key_size_
  std::vector<V> values_;
  std::vector<uint64_t> hashes_;       // hash value of the key in each slot, to compare keys only when they agree
  std::vector<uint32_t> buckets_;      // first slot of each bucket
  std::vector<uint32_t> chain_;        // next slot in the same bucket
  std::vector<uint32_t> previous_;     // order of use: towards the most recently used one
  std::vector<uint32_t> next_;         // order of use: towards the least recently used one
  uint32_t most_recent_{kNone};
  uint32_t least_recent_{kNone};
  size_t bucket_mask_{0};
  mutable std::mutex mutex_{};
};

template<class V>
FixedKeyCache<V>::FixedKeyCache(const size_t capacity, const size_t key_size)
    : capacity_(capacity),
      key_size_(key_size),
      keys_(capacity * key_size),
      values_(capacity),
      hashes_(capacity),
      buckets_(),
      chain_(capacity, kNone),
      previous_(capacity, kNone),
      next_(capacity, kNone) {
  if (capacity >= kNone) {
    throw std::invalid_argument("FixedKeyCache: the capacity is too large");
  }
  // At least twice as many buckets as entries, a power of two.
  size_t num_buckets = 1;
  while (num_buckets < 2 * capacity) {
    num_buckets *= 2;
  }
  buckets_.assign(capacity == 0 ? 0 : num_buckets, kNone);
  bucket_mask_ = num_buckets - 1;
}

template<class V>
uint64_t FixedKeyCache<V>::Hash(const uint8_t *key) const {
  // Eight bytes at a time, each step mixed by a multiplication; the rest byte by byte.
  uint64_t hash = 0x9E3779B97F4A7C15ULL ^ key_size_;
  size_t i = 0;
  for (; i + 8 <= key_size_; i += 8) {
    uint64_t word;
    std::memcpy(&word, key + i, 8);
    hash = (hash ^ word) * 0xBF58476D1CE4E5B9ULL;
    hash ^= hash >> 31;
  }
  for (; i < key_size_; ++i) {
    hash = (hash ^ key[i]) * 0x94D049BB133111EBULL;
  }
  hash ^= hash >> 29;
  hash *= 0xBF58476D1CE4E5B9ULL;
  hash ^= hash >> 32;
  return hash;
}

template<class V>
uint32_t FixedKeyCache<V>::Find(const uint8_t *key, const uint64_t hash) const {
  for (uint32_t slot = buckets_[hash & bucket_mask_]; slot != kNone; slot = chain_[slot]) {
    if (hashes_[slot] == hash && std::memcmp(keys_.data() + slot * key_size_, key, key_size_) == 0) {
      return slot;
    }
  }
  return kNone;
}

template<class V>
void FixedKeyCache<V>::Unlink(const uint32_t slot) {
  const uint32_t before = previous_[slot];
  const uint32_t after = next_[slot];
  if (before == kNone) {
    most_recent_ = after;
  } else {
    next_[before] = after;
  }
  if (after == kNone) {
    least_recent_ = before;
  } else {
    previous_[after] = before;
  }
  previous_[slot] = kNone;
  next_[slot] = kNone;
}

template<class V>
void FixedKeyCache<V>::PushFront(const uint32_t slot) {
  previous_[slot] = kNone;
  next_[slot] = most_recent_;
  if (most_recent_ != kNone) {
    previous_[most_recent_] = slot;
  }
  most_recent_ = slot;
  if (least_recent_ == kNone) {
    least_recent_ = slot;
  }
}

template<class V>
void FixedKeyCache<V>::RemoveFromBucket(const uint32_t slot) {
  uint32_t *link = &buckets_[hashes_[slot] & bucket_mask_];
  while (*link != slot) {
    link = &chain_[*link];
  }
  *link = chain_[slot];
  chain_[slot] = kNone;
}

template<class V>
bool FixedKeyCache<V>::Get(const uint8_t *key, V &value) {
  if (capacity_ == 0) {
    return false;
  }
  const uint64_t hash = Hash(key);
  std::lock_guard<std::mutex> lock(mutex_);
  const uint32_t slot = Find(key, hash);
  if (slot == kNone) {
    return false;
  }
  if (slot != most_recent_) {
    Unlink(slot);
    PushFront(slot);
  }
  value = values_[slot];
  return true;
}

template<class V>
void FixedKeyCache<V>::Add(const uint8_t *key, const V &value) {
  if (capacity_ == 0) {
    return;
  }
  const uint64_t hash = Hash(key);
  std::lock_guard<std::mutex> lock(mutex_);
  uint32_t slot = Find(key, hash);
  if (slot != kNone) {
    values_[slot] = value;
    if (slot != most_recent_) {
      Unlink(slot);
      PushFront(slot);
    }
    return;
  }
  if (size_ < capacity_) {
    slot = static_cast<uint32_t>(size_++);
  } else {
    slot = least_recent_;
    Unlink(slot);
    RemoveFromBucket(slot);
  }
  std::memcpy(keys_.data() + slot * key_size_, key, key_size_);
  hashes_[slot] = hash;
  values_[slot] = value;
  uint32_t &bucket = buckets_[hash & bucket_mask_];
  chain_[slot] = bucket;
  bucket = slot;
  PushFront(slot);
}

template<class V>
size_t FixedKeyCache<V>::Size() const {
  std::lock_guard<std::mutex> lock(mutex_);
  return size_;
}
}    // namespace pred
#endif    //LMC_LMC_PRED_INCLUDE_FIXEDKEYCACHE_HPP_

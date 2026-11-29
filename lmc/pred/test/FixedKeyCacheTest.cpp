#include "FixedKeyCache.hpp"

#include <algorithm>
#include <gtest/gtest.h>
#include <list>
#include <random>
#include <utility>
#include <vector>

namespace pred {
namespace {
using Key = std::vector<uint8_t>;

Key MakeKey(const size_t size, const uint8_t last) {
  Key key(size, 7);
  key.back() = last;
  return key;
}

// The same rules with a list: the front is the most recently used entry.
class ReferenceCache {
 public:
  explicit ReferenceCache(const size_t capacity) : capacity_(capacity) {}
  bool Get(const Key &key, int &value) {
    const auto it = Find(key);
    if (it == entries_.end()) {
      return false;
    }
    value = it->second;
    entries_.splice(entries_.begin(), entries_, it);
    return true;
  }
  void Add(const Key &key, const int value) {
    if (capacity_ == 0) {
      return;
    }
    const auto it = Find(key);
    if (it != entries_.end()) {
      it->second = value;
      entries_.splice(entries_.begin(), entries_, it);
      return;
    }
    if (entries_.size() == capacity_) {
      entries_.pop_back();
    }
    entries_.emplace_front(key, value);
  }
  [[nodiscard]] size_t Size() const { return entries_.size(); }

 private:
  std::list<std::pair<Key, int>>::iterator Find(const Key &key) {
    return std::find_if(entries_.begin(), entries_.end(), [&](const auto &entry) { return entry.first == key; });
  }
  size_t capacity_;
  std::list<std::pair<Key, int>> entries_{};
};
}    // namespace

TEST(FixedKeyCache, FindsWhatWasAddedAndNothingElse) {
  FixedKeyCache<double> cache(4, 3);
  const Key a{1, 2, 3};
  const Key b{1, 2, 4};
  double value = 0.0;
  EXPECT_FALSE(cache.Get(a.data(), value));
  cache.Add(a.data(), 1.5);
  EXPECT_TRUE(cache.Get(a.data(), value));
  EXPECT_EQ(value, 1.5);
  EXPECT_FALSE(cache.Get(b.data(), value));
  EXPECT_EQ(cache.Size(), 1u);
}

TEST(FixedKeyCache, AddingAKeyAgainReplacesItsValue) {
  FixedKeyCache<std::pair<double, double>> cache(2, 2);
  const Key a{0, 1};
  cache.Add(a.data(), {1.0, 2.0});
  cache.Add(a.data(), {3.0, 4.0});
  std::pair<double, double> value;
  ASSERT_TRUE(cache.Get(a.data(), value));
  EXPECT_EQ(value, std::make_pair(3.0, 4.0));
  EXPECT_EQ(cache.Size(), 1u);
}

TEST(FixedKeyCache, TheLeastRecentlyUsedEntryGoes) {
  FixedKeyCache<int> cache(3, 5);
  const auto a = MakeKey(5, 1);
  const auto b = MakeKey(5, 2);
  const auto c = MakeKey(5, 3);
  const auto d = MakeKey(5, 4);
  cache.Add(a.data(), 1);
  cache.Add(b.data(), 2);
  cache.Add(c.data(), 3);
  int value = 0;
  // a is used, so b is now the least recently used one and goes when d comes.
  ASSERT_TRUE(cache.Get(a.data(), value));
  cache.Add(d.data(), 4);
  EXPECT_EQ(cache.Size(), 3u);
  EXPECT_FALSE(cache.Get(b.data(), value));
  EXPECT_TRUE(cache.Get(a.data(), value));
  EXPECT_EQ(value, 1);
  EXPECT_TRUE(cache.Get(c.data(), value));
  EXPECT_TRUE(cache.Get(d.data(), value));
  // Now a is the least recently used one; replacing the value of c counts as a use too.
  cache.Add(c.data(), 30);
  cache.Add(b.data(), 2);
  EXPECT_FALSE(cache.Get(a.data(), value));
  EXPECT_TRUE(cache.Get(c.data(), value));
  EXPECT_EQ(value, 30);
}

TEST(FixedKeyCache, ACacheOfCapacityZeroHoldsNothing) {
  FixedKeyCache<int> cache(0, 4);
  const Key a{1, 2, 3, 4};
  cache.Add(a.data(), 1);
  int value = 0;
  EXPECT_FALSE(cache.Get(a.data(), value));
  EXPECT_EQ(cache.Size(), 0u);
}

TEST(FixedKeyCache, KeysThatDifferInTheLastByteOnlyAreDifferent) {
  const size_t key_size = 237;
  FixedKeyCache<int> cache(300, key_size);
  for (int last = 0; last < 256; ++last) {
    const auto key = MakeKey(key_size, static_cast<uint8_t>(last));
    cache.Add(key.data(), last);
  }
  for (int last = 0; last < 256; ++last) {
    const auto key = MakeKey(key_size, static_cast<uint8_t>(last));
    int value = -1;
    ASSERT_TRUE(cache.Get(key.data(), value));
    ASSERT_EQ(value, last);
  }
}

TEST(FixedKeyCache, AgreesWithASimpleReferenceOverManyRandomOperations) {
  for (const size_t capacity : {size_t{1}, size_t{7}, size_t{64}}) {
    for (const size_t key_size : {size_t{1}, size_t{9}, size_t{40}}) {
      FixedKeyCache<int> cache(capacity, key_size);
      ReferenceCache reference(capacity);
      std::mt19937_64 generator(capacity * 100 + key_size);
      // Few distinct keys, so that hits, replacements and evictions all happen often.
      std::vector<Key> keys;
      for (size_t n = 0; n < 3 * capacity + 2; ++n) {
        Key key(key_size);
        for (auto &byte : key) {
          byte = static_cast<uint8_t>(generator() % 3);
        }
        keys.push_back(key);
      }
      for (int step = 0; step < 20000; ++step) {
        const auto &key = keys[generator() % keys.size()];
        if (generator() % 2 == 0) {
          const int value = static_cast<int>(generator() % 1000);
          cache.Add(key.data(), value);
          reference.Add(key, value);
        } else {
          int value = -1;
          int expected = -2;
          const bool found = cache.Get(key.data(), value);
          ASSERT_EQ(found, reference.Get(key, expected)) << "step " << step;
          if (found) {
            ASSERT_EQ(value, expected) << "step " << step;
          }
        }
        ASSERT_EQ(cache.Size(), reference.Size());
      }
    }
  }
}
}    // namespace pred

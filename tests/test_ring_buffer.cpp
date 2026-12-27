#include "harness.hpp"

#include "biodsp/ring_buffer.hpp"
#include "biodsp/stats.hpp"
#include "biodsp/window.hpp"

int test_ring_buffer() {
  const int start = g_failures;
  biodsp::RingBuffer<int, 4> rb;
  EXPECT_TRUE(rb.empty());
  EXPECT_TRUE(rb.push(1));
  EXPECT_TRUE(rb.push(2));
  EXPECT_TRUE(rb.push(3));
  EXPECT_TRUE(rb.push(4));
  EXPECT_TRUE(rb.full());
  EXPECT_TRUE(!rb.push(5));
  EXPECT_EQ(rb[0], 1);
  EXPECT_EQ(rb[3], 4);
  int v = 0;
  EXPECT_TRUE(rb.pop(v));
  EXPECT_EQ(v, 1);
  rb.push_overwrite(5);
  rb.push_overwrite(6);
  EXPECT_EQ(rb[0], 3);
  EXPECT_EQ(rb.newest(), 6);

  biodsp::StreamingStats<4> st;
  st.push(1.0);
  st.push(2.0);
  st.push(3.0);
  st.push(4.0);
  EXPECT_NEAR(st.mean(), 2.5, 1e-12);
  EXPECT_NEAR(st.min(), 1.0, 0.0);
  EXPECT_NEAR(st.max(), 4.0, 0.0);
  st.push(5.0);
  EXPECT_NEAR(st.mean(), 3.5, 1e-12);

  biodsp::RuntimeWindowStats<8> rw;
  EXPECT_TRUE(rw.configure(3));
  rw.push(2.0);
  rw.push(2.0);
  rw.push(2.0);
  EXPECT_NEAR(rw.rms(), 2.0, 1e-12);
  EXPECT_NEAR(rw.stddev(), 0.0, 1e-12);

  biodsp::DelayLine<8> dl;
  EXPECT_TRUE(dl.configure(3));
  dl.push(1.0);
  dl.push(2.0);
  dl.push(3.0);
  dl.push(4.0);
  EXPECT_NEAR(dl.ago(0), 4.0, 0.0);
  EXPECT_NEAR(dl.ago(2), 2.0, 0.0);
  return g_failures - start;
}

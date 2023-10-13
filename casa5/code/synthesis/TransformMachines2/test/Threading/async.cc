#include <cstdlib>

#include <condition_variable>
#include <deque>
#include <future>
#include <iostream>
#include <mutex>
#include <thread>

//using namespace std::chrono_literals;
using namespace std::chrono;

template <
  class T,
  class Container = std::deque<T>>
class async_bounded_queue {
public:

  using size_type = typename Container::size_type;

private:

  typename Container::size_type m_max_size;

  Container m_container;

  std::mutex m_mutex;

  std::condition_variable m_cond_not_full;

  std::condition_variable m_cond_not_empty;

public:

  async_bounded_queue()
    : m_max_size(1) {}

  async_bounded_queue(size_type max_size)
    : m_max_size(max_size) {}

  async_bounded_queue(const async_bounded_queue& other) = delete;

  async_bounded_queue(async_bounded_queue&& other) = default;

  async_bounded_queue&
  operator=(const async_bounded_queue& rhs) = delete;

  async_bounded_queue&
  operator=(async_bounded_queue&& rhs) {
    m_max_size = std::move(rhs).m_max_size;
    m_container = std::move(rhs).m_container;
    m_mutex = std::move(rhs).m_mutex;
    m_cond_not_full = std::move(rhs).m_cond_not_full;
    m_cond_not_empty = std::move(rhs).m_cond_not_empty;
    return *this;
  }

  size_type
  max_size() const {
    return m_max_size;
  }

  size_type
  size() const {
    std::lock_guard<decltype(m_mutex)> lk(m_mutex);
    return m_container.size();
  }

  bool
  empty() const {
    return size() == 0;
  }

  template <class TT>
  void
  push(TT&& t) {
    std::unique_lock<decltype(m_mutex)> lk(m_mutex);
    m_cond_not_full.wait(
      lk,
      [this]() { return m_container.size() < m_max_size; });
    m_container.push(std::forward<TT>(t));
    m_cond_not_empty.notify_one();
  }

  template <class... Args>
  void
  emplace(Args&&...args) {
    std::unique_lock<decltype(m_mutex)> lk(m_mutex);
    m_cond_not_full.wait(
      lk,
      [this]() { return m_container.size() < m_max_size; });
    m_container.template emplace_back<Args...>(args...);
    m_cond_not_empty.notify_one();
  }

  T
  pop() {
    std::unique_lock<decltype(m_mutex)> lk(m_mutex);
    m_cond_not_empty.wait(lk, [this]() { return m_container.size() > 0; });
    T result = m_container.front();
    m_container.pop_front();
    m_cond_not_full.notify_one();
    return result;
  }
};

class CFArray {};

void
prep_cf(
  unsigned repeat,
  unsigned latency_ms,
  std::shared_ptr<async_bounded_queue<CFArray>> q) {
  while (repeat-- > 0) {
    std::cout << "produce " << repeat << std::endl;
    q->emplace();
    std::this_thread::sleep_for(std::chrono::milliseconds(latency_ms));
  }
}

int
main(int argc, char *argv[]) {
  if (argc != 3) {
    std::cout << "usage: " << argv[0]
              << " CF_LATENCY GRID_LATENCY" << std::endl;
    return EXIT_FAILURE;
  }
  unsigned cf_latency_ms = std::stoul(argv[1]);
  unsigned grid_latency_ms = std::stoul(argv[2]);
  unsigned repeat = 5;
  auto q = std::make_shared<async_bounded_queue<CFArray>>(2);
  auto f = std::async(prep_cf, repeat, cf_latency_ms, q);
  while (repeat-- > 0) {
    q->pop();
    std::cout << "consume " << repeat << std::endl;
    std::this_thread::sleep_for(std::chrono::milliseconds(grid_latency_ms));
  }
  f.wait();
  return EXIT_SUCCESS;
}

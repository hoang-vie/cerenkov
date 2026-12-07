#ifndef RNGWrapper_h
#define RNGWrapper_h 1

#include "G4Exception.hh"
#include "tls.hh"

template <class T> class RNGWrapper {
public:
  static void set(T* object, double (T::*func)(void));
  static double rng(void);

private:
  static G4ThreadLocal T* m_obj;
  static G4ThreadLocal double (T::*m_func)(void);
};

template <class T> G4ThreadLocal T* RNGWrapper<T>::m_obj = nullptr;
template <class T> G4ThreadLocal double (T::*RNGWrapper<T>::m_func)(void) = nullptr;

template <class T> void RNGWrapper<T>::set(T* object, double (T::*func)(void)) {
  m_obj = object;
  m_func = func;
}

template <class T> double RNGWrapper<T>::rng(void) {
  if (!m_obj || !m_func) {
    G4Exception("RNGWrapper::rng", "UninitializedRNGWrapper", FatalException,
                "Thread-local RNGWrapper called before RNGWrapper::set().");
  }
  return (m_obj->*m_func)();
}

#endif

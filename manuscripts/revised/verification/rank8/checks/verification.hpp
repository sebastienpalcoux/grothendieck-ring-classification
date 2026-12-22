// Common checks for the C++ verifiers. Include before standard headers.
#ifndef RANK_EIGHT_VERIFICATION_HPP
#define RANK_EIGHT_VERIFICATION_HPP
#ifdef NDEBUG
# error "The rank-eight calculations require assertions."
#endif
// Ask libstdc++ to check array and vector subscripts as well.
#if defined(__GNUC__) && !defined(_GLIBCXX_ASSERTIONS)
# define _GLIBCXX_ASSERTIONS 1
#endif
#endif

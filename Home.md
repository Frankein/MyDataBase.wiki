# Forecasting Portfolio Covariance and Its Application in Asset Allocation

Hongye Fang, NUS Risk Management Institution MFE Program candidate

March, 2019

## Abstract

This paper investigates how GARCH model can help people forecast covariance and the way to implement the method in some of the popular asset allocation models.

Key words: GARCH, Asset Allocation, Covariance prediction, Volatility

## Introduction

Since the epoch-making discovery of Henry Markowitz's portfolio theory, the idea of diversification has been buried in people's mind and guided people's investment decision making. Portfolio theory has been proved as the foundation of modern asset pricing theory as well as powerful tools for people's better management of assets. However, when theory comes to reality, people notice that the most annoying issue of applying Markowitz's portfolio theory comes from information delay. Specifically, information delay means that the information we use to modeling portfolios is purely historical information without any further efforts to squeeze prediction. In other word, when we apply traditional mean-variance portfolio analysis, the implied assumption is portfolios' historical covariance does not change in the future.

Inspired by financial time series analysis course I took in the program, the idea of using forecasted covariance matrix to substitute historical covariance matrix occurred to me: although forecasting return is never a reliable topic, but financial practices from last 70s showed that forecasting volatility is somewhat feasible. Motivated by curiosity, this article aims at taking advantage of GARCH model's prediction power to achieve enhancement of traditional asset allocation model.

The arrangement of the article is as following: Section 1 makes a comprehensive comparison of volatility measurements published in recent 30 years and test their suitability in main stream China index including HS300, ZZ500, SZ50, Second Board Index and China Bond New Composite Index(Total return). Section 2 tests how accuracy the forecast is using three candidates: GARCH, historical covariance and EWMA, in term of six selected loss function. Section 3 dive into the exploration of what distribution should be adopted in GARCH model and introduce a kernel density estimation method to help select the best fit reality. Section 4 introduce multi-variable model and test its performance in a horse race with historical and EWMA model. In order to rule out of data snooping, Section 5 checks the robustness of the model. Section 6 concludes and puts forward some flaws of the model and what deserve future exploration.

## 1 Volatility Estimator and Its Properties

In financial markets, we define volatility as the statistical measurement of how a feature deviates from its mean. Specifically, we define volatility as the square root of second moment of the return of an underline financial asset. However, calculate volatility via only close price time to time may not be the most efficient way to approach the true volatility of a stochastic process. For example, imagine there is a stochastic process:

$$\frac{dS(t)}{S(t)} = \mu dt + \sigma dB(t)$$

where $B(t)$ is a *Wennie Process*.

Scholars have proved that there are many other way to estimate the true $\sigma$ from sample price movement $S(t)$ we observe. Generally, we have two different kinds of methodologies, one is use high frequent data and the other is use other intra-day information such as open, high, and low price. Referring to related past thirty years, I choice six different kinds of intraday-measurements:

$$
\sigma_{close-to-close} = \sqrt{N}\sqrt{\frac{\Sigma[ln(\frac{close_{i+1}}{close_i})^2]}{n-1}}
$$

$$
\sigma_{parkinson} = \sqrt{N}\sqrt{\frac{\Sigma[ln(\frac{high_{i}}{low_i})^2]}{n \times 4ln2}}
$$

$$
\sigma_{Garman-Klass} = \sqrt{N} \sqrt{\frac{1}{n}\{\Sigma\frac{1}{2}[ln(\frac{high_{i}}{low_i})^2]-\Sigma(2ln2-1)[ln(\frac{close_{i}}{open_i})^2]\}}
$$

$$
\sigma_{Roger-Satchell} = \sqrt{N}\sqrt{\frac{1}{n}\Sigma[ln(\frac{high_i}{close_i})ln(\frac{high_i}{open_i})+ln(\frac{low_i}{close_i})ln(\frac{low_i}{open_i})]}
$$

$$
\sigma_{Garman-Klass-Yang-Zhang} = \sqrt{N} \sqrt{\frac{1}{n}\Sigma\{[ln(\frac{open_i}{close_i})]^2+\frac{1}{2}[ln(\frac{high_i}{low_i})]^2-(2ln2-1)[ln(\frac{close_i}{open_i})]^2\}}
$$

$$
\sigma_{Yang-Zhang} = \sqrt{N}\sqrt{\sigma_{close-to_close}^2+k\times \sigma_{open-to-close}^2 + (1-k)\times\sigma_{Roger-Satchell}^2}
$$

where $k=\frac{0.34}{1+\frac{N+1}{N-1}}$ given by *yangzhang's paper*.

and realized volatility using high frequent data:

$$
RV_t = \Sigma^m_{i=1} r^2_{i,t}
$$

which Bollerslev(2000) proved realized volatility is the unbiased estimator of true volatility $\sigma$.

Professor Siddharth Arora make a summary for these estimators and he defines theoretical convergence speed is how fast the estimator approaches true $\sigma$ in the stochastic process.

| Methodologies                 | advantages                                                             | disadvantages                                                                                     | Convergency |
| ----------------------------- | ---------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------- | ----------- |
| close2close                   | Most common estimator                                                  | Convergence speed is low                                                                          | 1           |
| Parkinson                     | Simple with high convergence speed                                     | Systematically underestimated volatility and it can only handle Geometric Brownian Motion         | 5.2         |
| Garman-Klass(GK)          | Simple with high convergence speed                                     | Can not handle jump effect                                                                        | 7.4         |
| Rogers-Satchell(RS)           | Catch trend effect                                                     | Can not handle jump effect                                                                        | 8           |
| Garman-Klass-yang-zhang(GKYZ) | Catch both trend and jump effect                                       | Efficiency is lower than YangZhang                                                                | 8           |
| Yang-Zhang                    | Catch both trend and jump effect with most highest estimate efficiency | If volatility is mainly made via jump effect, Yang-Zhang is very close to close-to-close estimator | 14          |

Trend effect refer to a stochastic process with non-zero drift item, i.e

$$\frac{dS(t)}{S(t)} = \mu dt + \sigma dB(t)$$

with a $|\mu|>0$. While jump effect describes the effect that there is a jump between close price of day t-1 and the open price of day t.

For illustration purpose, here I plot a rolling 20-day annualized volatility of SZ50 index:

![fig-1 Rolling 20 day plot of SZ50 index's volatility](pic1.png)

For finding the best estimator in China stock market, I hereby use adjusted realized volatility as representative of *true volatility* and then use $R^2$ of ols as a criterion. Considering China stock market's volatility dominated via jump effect, therefore adjusted realized volatility is as the following:

$$RV_{adj} = \sqrt{\frac{ln(\frac{close_{t-1}}{open_t})^2+RV^2}{2}}$$

Here is the main results in SZ50 index (for other index please refer to Appendix-2), for better illustration here I present the square root $R^2$ :

|                | close2close | parkinson | roger_satchell | garman_class | GKYZ    | yangzhang | realized |
| -------------- | ----------- | --------- | -------------- | ------------ | ------- | --------- | -------- |
| close2close    | 100.00%     | 80.87%    | 47.23%         | 60.86%       | 92.90%  | 91.70%    | 61.55%   |
| parkinson      | 80.87%      | 100.00%   | 89.29%         | 95.65%       | 87.39%  | 91.01%    | 39.41%   |
| roger_satchell | 47.23%      | 89.29%    | 100.00%        | 98.32%       | 63.43%  | 76.73%    | 11.99%   |
| garman_class   | 60.86%      | 95.65%    | 98.32%         | 100.00%      | 73.00%  | 86.02%    | 22.83%   |
| GKYZ           | 92.90%      | 87.39%    | 63.43%         | 73.00%       | 100.00% | 95.00%    | 50.01%   |
| yangzhang      | 91.70%      | 91.01%    | 76.73%         | 86.02%       | 95.00%  | 100.00%   | 49.01%   |
| realized       | 61.55%      | 39.41%    | 11.99%         | 22.83%       | 50.01%  | 49.01%    | 100.00%  |

Some interesting finding we can draw from the table:

* compering with other estimators parkinson volatility does systematically under estimate true volatility
* estimators with similar structure has higher explain power to each other, such as GKYZ and yangzhang
* for the true volatility we set (i.e. adjusted realized volatility), close to close estimator is the one most close to true volatility

clearly above conclusion may not be robust since we only test these estimators with one time horizon, which is 20 days. A robust ness check woth some more different time horizon is provided :

![robustness check as for time window](pic2.png)

Interestingly, we find the curves followed a same pattern, which is :

* all of these curvers shows the correlation increase with time horizon
* the larger the time horizon is , the less the gaps of different estimators are. Such phenomenon indicating the truth that for a large 

## 2 On the Accuracy of Forecasting in Single Asset Case

Before we apply GARCH model in asset allocation model, we need check the relative predict power of GARCH gainst other possible candidates. Although, realized volatility family model and stochastic volatility model are very popular these days, for simplicity and consistence I arbitrarily choose historical model and EWMA model as main candidates against GARCH.

### 2.1 Historical Model

In historical model, the prediction of future volatility is equal to historical volatility with same time horizon, which is:

$$\sigma_{t+1} = \sigma_{t}$$

### 2.2 EWMA(Exponential Weighted Moving Average) Model

EWMA model assume volatility moves like a moving average process with an exponential weight:

$$\sigma_{t+1} = \lambda\sigma_t^2+(1-\lambda)\mu_t^2$$

where $\lambda$ is decay coefficient, $\sigma_t$ is historical volatility and $\mu_t^2$ is square of return at time t.

### 2.3 GARCH family

Bollerslev (1986) invented GARCH models in order to overcome the difficulties when fitted ARCH models, and thus wined great success almost instantaneously. With the successfully implementation of GARCH model, scholars are not satisfied with some of its assumptions and therefore they revised some of the fundamental assumptions and invent many other kinds GARCH models, which we called GARCH family. 

As for simplicity and many researches show that GARCH(p=1, q=1) is efficient enough for main stream financial time series problem, we introduce GARCH family model in the form of $p=1$ and $q=1$ (which means conditional variance and realized variance are in one period lag).

#### GARCH(1,1)

GARCH(1,1) assumes variance of a certain time series move follow a auto-regression manner:

$$h_t = \omega + \alpha\epsilon^2_{t-1}+\beta h_{t-1}$$
$$\epsilon_t = z_t\sqrt{h_t}$$
$$z_t \tilde{\quad} i.i.d(0,1)$$

where $h_t$ is conditional variance of time $t$, $\epsilon_{t-1}^2$ is realized variance of time $t-1$. GARCH set a auto-regression of conditional variance, which means it believes that future conditional variance if in a linear form of its lag-one values and lag-one realized variance. Moreover, GARCH assumes that realized variance is determined via a white noise's square term $z_t^2$ multiplies conditional variance.

Generally, GARCH use the assumption that realized variance is unbiased estimator of future conditional variance:

$$E_{t-1}(\epsilon_t^2) = E_{t-1}(z_t^2h_t) = E_{t-1}(h_t)=h_t$$

and the precise expression of conditional variance in GARCH:

$$h_t = Var(\epsilon_t^2|F_{t-1}) = \frac{\omega}{1-\beta}+\alpha(\epsilon_{t-1}^2+\beta\epsilon^2_{t-2}+\beta^2\epsilon^2_{t-3}+...)$$

For some more GARCH models, we mainly focusing on four different members of GARCH family: GARCH, GJRGARCH, EGARCH and TGARCH, which implement different assumptions to address leverage effect. All of these four models can be estimator in Python-arch package using MLE or quasi-MLE method.

#### EGARCH(1,1)

EGARCH(1,1) assumes positive and negative return have different effect to volatility: 

$$ln h_t = \omega + \alpha(|\epsilon_{t-1}|-E(|\epsilon_{t-1}|))+\theta\epsilon_{t-1}+\beta ln h_{t-1}$$
$$\epsilon_t = z_t\sqrt{h_t}$$
$$z_t \tilde{\quad} i.i.d(0,1)$$

#### GJRGARCH(1,1)

GJRGARCH(1,1) use a identification function to split negative shock from positive shock:

$$h_t = \omega + \alpha \epsilon_{t-1}^2 + \theta I^{-1}_{t-1}\epsilon_{t-1}^2+\beta h_{t-1}$$
$$\epsilon_t = z_t\sqrt{h_t}$$
$$z_t \tilde{\quad} i.i.d(0,1)$$

clearly, $I^{-1} = 1$ if $\epsilon<0$ otherwise $I^{-1}=0$. The model puts more weights on negative return that positive returns.

#### TGARCH(1,1)

TGARCH(1,1) combines the methodologies in both EGARCH and GJRGARCH:

$$\sqrt{h_t} = \omega + \alpha|\epsilon_{t-1}|+\theta I^{-1}_{t-1}|\epsilon_{t-1}|+\beta\sqrt{h_{t-1}}$$
$$\epsilon_t = z_t\sqrt{h_t}$$
$$z_t \tilde{\quad} i.i.d(0,1)$$

If we set $\epsilon<0$ the parameter is $\alpha+\theta$ while $\epsilon>0$'s parameter is $\alpha$.

### 2.1 The Forecasting method

Tim Bollerslev(1998) wrote: 

> However, while the squared innovation provides an unbiased estimate for the latent volatility factor, it may yield very noisy measurements **due to idiosyncratic error term**. This component typically displays a large degree of observation-by-observation variation relative to conditional variance, rendering the faction of the squared return variation attributable to the volatility process low.

He described the dilemma of forecasting volatility: forecasting will never be precise because the future volatility will always be dominated by noise term, which is $z_t$ in $\epsilon_t = z_t\sqrt{h_t}$. But we still have interests in the relative predictability among some most popular models, as long as any modification in our model can generate any progress of our allocation model.

We choice 6 kinds of loss function to describe both linear and non-linear loss in our model:

$$MSE = (\hat{\sigma}^2-H)^2$$
$$MAE = |\hat{\sigma}-\sqrt{H}|$$
$$HMSE = (\frac{\hat{\sigma}-H}{H})^2$$
$$HMAE = |\frac{\hat{\sigma}-H}{H}|$$
$$QLIKE = logH +\frac{\hat{\sigma}^2}{H}$$
$$R2LOG = (log\hat{\sigma}^2 - logH)^2$$

MSE captures the loss in quadratic form while HMSE is a revised version that captures quadratic loss in percentage. Similarly, MAE captures 
Under each loss function we calculate we calculate estimated volatility $\hat{\sigma}$ and then compare it with the future realized counter party.

## 3 On the Distribution of GARCH

## 4 Application in Asset Allocation Model

### 4.1 Application in Asset Allocation with CCC Model

### 4.2 Application in Asset Allocation with DCC Model

## 5 Robustness Check

## 6 Conclusion and Further Exploration

## some Coding issue

### Appendix 1- GED distributions and its estimation in GARCH

GED stands for Generalized Error Distribution, the density function usually written as:

$$
\begin{aligned}
f(z_t;\nu) &= \frac{\nu exp[-(\frac{1}{2})|\frac{z_t}{\lambda}|^\nu]}{\lambda2^{1+1/\nu}\Gamma(1/\nu)} \\
           &= C(\nu)exp[-(\frac{1}{2})|\frac{z_t}{\lambda}|^\nu] \\
\end{aligned}
$$

$$
\begin{aligned}
\lambda &= [2^{-2/\nu}\Gamma(\frac{1}{\nu})\Gamma(\frac{3}{\nu})]^{\frac{1}{2}} \\
\end{aligned}
\quad
\quad
\begin{aligned}
C(\nu) = \frac{\nu}{2}[\frac{\Gamma(\frac{3}{\nu})}{\Gamma(\frac{1}{\nu})^3}]^\frac{1}{2} \\
\end{aligned}
$$

$where: \quad -\infty < z_t < \infty, 0 < \nu < \infty$, $\nu$ is tail-thickness parameter

Specifically, for a GARCH model we define $z_t$ with following features:

$$
z_t(\theta) = \frac{\epsilon_t(\theta)}{\sigma_t(\theta)} \\
z_t(\theta) \tilde{\quad} i.i.d N(0,1)\\
z_t(\theta) \tilde{\quad} f(z_t(\theta);\eta)
$$

where $\eta$ nuisance parameter. Clearly, the $z_t$ is standardized innovation term.

Followed Rossi(2013), a generalized form of likelihood function of GARCH(1,1) is as below:

$$l_t(y_t;\psi) = log\{f[z_t(\theta);\eta]\} - \frac{1}{2}log[\sigma^2_t(\theta)]$$

where $\psi'=(\theta', \eta')$ and the score vector for the t-th observation is:

$$\frac{\partial l_t(y_t,\psi)}{\partial \theta} = f[z_t(\theta);\eta]^{-1}f'[z_t(\theta);\eta]\frac{\partial z_t(\theta)}{\partial \theta}-\frac{1}{2}[\sigma^2_t(\theta)]^{-1}\frac{\partial z_t(\sigma_t^2)}{\partial \theta} $$

therefore, as for GED we also have a likelihood function:

$$
\begin{aligned}
l_t(\psi) &= log\{f[z_t(\theta);\eta]\} - \frac{1}{2}log[\sigma^2_t(\theta)]\\
&= log(C(\nu)) - \frac{1}{2}\{log[\sigma^2_t(\theta)]+|\frac{z_t}{\lambda}|^\nu\}
\end{aligned}
$$

$$
\begin{aligned}
L(\psi) = \Sigma l_t(\psi) &= nlog(C(\nu)) - \frac{1}{2}\Sigma\{log[\sigma^2_t(\theta)]+|\frac{z_t}{\lambda}|^\nu\}
\end{aligned}
$$

Then the parameter we need to find is $\theta$ that maximize the Log-likelihood function above.

$\theta = argmax \quad L(\psi(\theta))$
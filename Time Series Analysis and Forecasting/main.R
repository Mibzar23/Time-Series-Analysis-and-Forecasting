# ----- IMPORT -----

# Libraries.
library(forecast)

# Datasets.
a23_nox <- read.csv("data/a23_nox.csv")
em_house_prices <- read.csv("data/em_house_prices.csv")

# Default visualisation window.
def_par <- par(no.readonly=TRUE)

# Functions.
#Function to produce P-values for the Ljung-Box test for different lags
#where an ARMA(p,q) model has been fitted.
#Note that k must be > p+q
#Number of degrees of freedom for the test = k-p-q

#Arguments for the function "LB_test"
#resid = residuals from a fitted ARMA(p,q) model.

#max.k = the maximum value of k at which we perform the test
#Note that the minimum k is set at p+q+1 (corresponding to a test with one degree
#of freedom)

#p = Order of the AR part of the model
#q = Order of the MA part of the model 

#The function returns a table with one column showing the number of degrees 
#of freedom for the test and the other the associated P-value.

LB_test<-function(resid,max.k,p,q){
 lb_result<-list()
 df<-list()
 p_value<-list()
  for(i in (p+q+1):max.k){
   lb_result[[i]]<-Box.test(resid,lag=i,type=c("Ljung-Box"),fitdf=(p+q))
   df[[i]]<-lb_result[[i]]$parameter
   p_value[[i]]<-lb_result[[i]]$p.value
  }
 df<-as.vector(unlist(df))
 p_value<-as.vector(unlist(p_value))
 test_output<-data.frame(df,p_value)
 names(test_output)<-c("deg_freedom","LB_p_value")
 return(test_output)
}


#Function to produce P-values for the Ljung-Box test for different lags
#where an ARIMA(p,d,q)x(P,D,Q)_h model has been fitted.
#Note that k must be > p+q+P+Q 
#Number of degrees of freedom for the test = k-p-q-P-Q

#Arguments for the function "LB_test"
#resid = residuals from a fitted ARIMA(p,d,q)x(P,D,Q)_h model

#max.k = the maximum value of k at which we perform the test
#Note that the minimum k is set at p+q+P+Q+1 (corresponding to a test with one degree
#of freedom)

#p = Order of the non-seasonal AR part of the model
#q = Order of the non-seasonal MA part of the model
#P = Order of the seasonal AR part of the model
#Q = Order of the seasonal MA part of the model 

#The function returns a table with one column showing the number of degrees 
#of freedom for the test and the other the associated P-value.

LB_test_SARIMA<-function(resid,max.k,p,q,P,Q){
 lb_result<-list()
 df<-list()
 p_value<-list()
  for(i in (p+q+P+Q+1):max.k){
   lb_result[[i]]<-Box.test(resid,lag=i,type=c("Ljung-Box"),fitdf=(p+q+P+Q))
   df[[i]]<-lb_result[[i]]$parameter
   p_value[[i]]<-lb_result[[i]]$p.value
  }
 df<-as.vector(unlist(df))
 p_value<-as.vector(unlist(p_value))
 test_output<-data.frame(df,p_value)
 names(test_output)<-c("deg_freedom","LB_p_value")
 return(test_output)
}

# ----- Q1: AX23_NOX - TIME SERIES ANALYSIS -----
# ----- EXPLORATORY TIME SERIES ANALYSIS -----
# Transform to time series of nitrous oxides.
X.t <- ts(a23_nox$daily_mean_nox)

# Plot the original time series of nitrous oxides.
ts.plot(X.t, 
        ylab=expression(N[2]*O), 
        main="Daily Mean Nitrous Oxides Levels from February to September 2017")
abline(lm(X.t ~ time(X.t)), lty=2, col="red") # trend.

# Autocorrelation and partial-autocorrelation plots.
par(mfrow=c(1,2))

    # ACF.
    acf(X.t, 
        lag.max=90, 
        ylim=c(-1,1), 
        ylab="Sample Autocorrelation", 
        main=expression(bold("Autocorrelation Function for " * N[2]*O)))

    # PACF.
    pacf(X.t, 
         lag.max=90, 
         ylim=c(-1,1), 
         ylab="Sample Partial Autocorrelation", 
         main=expression(bold("Partial Autocorrelation Function for " * N[2]*O)))

par(def_par)

# Differencing at lag 7.
Y.t <- diff(X.t, lag=7)

# Plot seasonally differenced time series.
ts.plot(Y.t, 
        main="Seasonally Differenced Time Series (Lag 7)", 
        ylab=expression(paste("Differenced (lag 7) " * N[2]*O)))

# Autocorrelation and partial-autocorrelation plots of the seasonally differenced time series.
par(mfrow=c(1,2))

    # ACF.
    acf(Y.t, 
        lag.max=90, 
        ylim=c(-1,1), 
        ylab="Sample Autocorrelation", 
        main="ACF for Seasonally Differenced Time Series")

    # PACF.
    pacf(Y.t, 
         lag.max=90, 
         ylim=c(-1,1), 
         ylab="Sample Partial Autocorrelation", 
         main=expression(bold("PACF for Seasonally Differenced " * N[2]*O)))

par(def_par)

# ----- FIT MODEL -----
# Fitting a SARIMA model (p, d, q) x (P, D, Q)_h.
model1 <- arima(X.t,
                order=c(1,0,1),
                seasonal=list(order=c(1,0,1), period=7),
                method="ML")

model1

# Fitting a SARIMA model (p, d, q) x (P, D, Q)_h.
model2 <- arima(X.t,
                order=c(0,0,1),
                seasonal=list(order=c(0,0,1), period=7),
                method="ML")

model2

# Fitting a SARIMA model (p, d, q) x (P, D, Q)_h.
model3 <- arima(X.t,
                order=c(1,0,0),
                seasonal=list(order=c(1,0,0), period=7),
                method="ML")

model3

# Fitting a SARIMA model (p, d, q) x (P, D, Q)_h.
model4 <- arima(X.t,
                order=c(1,0,0),
                seasonal=list(order=c(0,0,1), period=7),
                method="ML")

model4

# Fitting a SARIMA model (p, d, q) x (P, D, Q)_h.
model5 <- arima(X.t,
                order=c(0,0,1),
                seasonal=list(order=c(1,0,0), period=7),
                method="ML")

model5

# Evaluation of the best model.
# Residuals of model3.
model_res <- residuals(model3)

# Run the Ljung-Box test for model3 with 30 lags.
lb_results <- LB_test_SARIMA(resid = residuals(model3), 
                             max.k = 16, 
                             p = 1, 
                             q = 0, 
                             P = 1, 
                             Q = 0)

# Graph.
par(mfrow=c(3,1))
    # Plot of the residuals.
    ts.plot(model_res,
            ylab="Residuals",
            main="Time Plot of Residuals")

    # Plot the ACF of residuals.
    acf(model_res, lag.max=90,
        ylab="Sample Autocorrelation",
        main="Autocorrelation Function for Residuals")
    
    # Plot Ljung-Box test.
    plot(lb_results$deg_freedom, lb_results$LB_p_value, 
        main="Model 3 Ljung-Box Test",
        xlab="Degrees of Freedom", 
        ylab="P-value",
        ylim=c(0, 1))        
    abline(h=0.05, col="red", lty=2)
par(def_par)



# ----- Q2: EM_HOUSE_PRICES - TIME SERIES ANALYSIS AND FORECASTING -----
# ----- EXPLORATORY TIME SERIES ANALYSIS -----
# Transform the house prices data to time series.
X.t <- ts(em_house_prices$average_price_gbp, start=2010, frequency=12)

# Plot the original time series.
ts.plot(X.t,
        main="Monthly Average House Prices from January 2010 to December 2019",
        ylab="Price (£)")
abline(lm(X.t ~ time(X.t)), lty=2, col="red") # trend.

# Autocorrelation plot.
acf(X.t, 
    lag.max=nrow(em_house_prices), 
    ylim=c(-1,1),
    main="Autocorrelation Function for House Price",
    ylab="Sample Autocorrelation")

# Seasonal difference on X.t at lag 12 (monthly data).
Y.t <- diff(X.t, lag=12)

# Plot the seasonally differenced time series.
ts.plot(Y.t,
        main="Seasonally Differenced Time Series (Lag 12)",
        ylab="Differenced (lag 12) Price")

# Autocorrelation plot of Y.t.
acf(Y.t, 
    lag.max=36, 
    ylim=c(-1,1),
    ylab="Sample Acutocorrelation",
    main="ACF for Seasonally Differenced House Prices")

# First difference of Y.t.
W.t <- diff(Y.t, lag=1)

# Plot the differenced time series.
ts.plot(W.t,
        main="First-Difference of Seasonally Differenced Time Series",
        ylab="1st-diff of Seasonal House Price")

# Autocorrelation and partial-autocorrelation plots of W.t.
par(mfrow=c(1,2))

    # ACF.
    acf(W.t, 
        lag.max=100, 
        ylim=c(-1,1),
        ylab="Sample Autocorrelation", 
        main=expression(bold("Autocorrelation Function for " * W[t])))

    # PACF.
    pacf(W.t, 
        lag.max=100, 
        ylim=c(-1,1),
        ylab="Sample Partial Autocorrelation", 
        main=expression(bold("Partial Autocorrelation Function for " * W[t])))

par(def_par)

# ----- FIT MODEL -----
# Fitting a SARIMA model (p, d, q) x (P, D, Q)_h.
model1 <- arima(X.t,
                order=c(0,1,1),
                seasonal=list(order=c(0,1,1), period=12),
                method="ML")

model1

# Fitting a SARIMA model (p, d, q) x (P, D, Q)_h.
model2 <- arima(X.t,
                order=c(1,1,0),
                seasonal=list(order=c(0,1,1), period=12),
                method="ML")

model2

# Evaluation of the best model.
# Residuals of model2.
model_res <- residuals(model2)

# Run the Ljung-Box test for model2 with 24 lags.
lb_results <- LB_test_SARIMA(resid = residuals(model2), 
                             max.k = 26, 
                             p = 1, 
                             q = 0, 
                             P = 0, 
                             Q = 1)

# Graph.
par(mfrow=c(3,1))
    # Plot of the residuals.
    ts.plot(model_res,
            ylab="Residuals",
            main="Time Plot of Residuals")

    # Plot the ACF of residuals.
    acf(model_res, lag.max=90,
        ylab="Sample Autocorrelation",
        main="Autocorrelation Function for Residuals")
    
    # Plot Ljung-Box test.
    plot(lb_results$deg_freedom, lb_results$LB_p_value, 
        main="Model 2 Ljung-Box Test",
        xlab="Degrees of Freedom", 
        ylab="P-value",
        ylim=c(0, 1))        
    abline(h=0.05, col="red", lty=2)
par(def_par)

# Modifying model2 as a baseline to solove non-significant P-values.
model2.1 <- arima(X.t,
                  order=c(2,1,0),
                  seasonal=list(order=c(0,1,1), period=12),
                  method="ML")

model2.1

model2.2 <- arima(X.t,
                  order=c(1,1,1),
                  seasonal=list(order=c(0,1,1), period=12),
                  method="ML")

model2.2

model2.3 <- arima(X.t,
                  order=c(2,1,1),
                  seasonal=list(order=c(0,1,1), period=12),
                  method="ML")

model2.3

# Evaluation of the best model.
# Residuals of model2.3.
model_res <- residuals(model2.3)

# Run the Ljung-Box test for model2.3 with 24 lags.
lb_results <- LB_test_SARIMA(resid = residuals(model2.3), 
                             max.k = 28, 
                             p = 2, 
                             q = 1, 
                             P = 0, 
                             Q = 1)

# Graph.
par(mfrow=c(3,1))
    # Plot of the residuals.
    ts.plot(model_res,
            ylab="Residuals",
            main="Time Plot of Residuals")

    # Plot the ACF of residuals.
    acf(model_res, lag.max=90,
        ylab="Sample Autocorrelation",
        main="Autocorrelation Function for Residuals")
    
    # Plot Ljung-Box test.
    plot(lb_results$deg_freedom, lb_results$LB_p_value, 
        main="Model 2.3 Ljung-Box Test",
        xlab="Degrees of Freedom", 
        ylab="P-value",
        ylim=c(0, 1))        
    abline(h=0.05, col="red", lty=2)
par(def_par)

# ----- FINAL EVALUATION -----
# Train/test split forecasting.
# Define a 6 month test window.
test_window <- 6
n <- length(X.t)

# Split the data into training and testing sets.
train_X <- ts(X.t[1:(n - test_window)], start=start(X.t), frequency=12)
test_X <- ts(X.t[(n - test_window + 1):n], start=time(X.t)[n - test_window + 1], frequency=12)

# Fit the final SARIMA(2,1,1)(0,1,1)_12.
train_model <- arima(train_X, 
                     order=c(2,1,1), 
                     seasonal=list(order=c(0,1,1), period=12), 
                     method="ML")

# Generate the 6 month forecast.
final_forecast <- forecast(train_model, h=test_window)

# Print the accuracy metrics.
accuracy(final_forecast, test_X)

# Plot the forecast vs actual values.
plot(final_forecast, 
     main="6 Month Forecast: SARIMA(2,1,1)(0,1,1)[12]",
     ylab="Average House Price", 
     xlab="Year",
     flwd=2)

lines(test_X, col="red", lwd=2)  # overlay the actual test set data in red.

legend("topleft", 
       legend=c("Historical Data", "Forecast", "Ground Truth", "80% Confidence Interval", "95% Confidence Interval"), 
       col=c("black", "blue", "red", "gray", "gray90"), 
       lty=c(1, 1, 1, 1, 1), 
       lwd=c(2, 2, 2, 5, 5))

# ----- FORECASTING -----
# Forecast the next 6 unknown months.
final_forecast <- forecast(model2.3, h=6)

# Plot the final forecast.
plot(final_forecast, 
     main="Average House Price (£) in East Midlands - First Semester of 2020 Forecast",
     ylab="Average House Price", 
     xlab="Year",
     flwd=2)

legend("topleft", 
       legend=c("Historical Data", "Forecast", "80% Confidence Interval", "95% Confidence Interval"), 
       col=c("black", "blue", "gray", "gray60"), 
       lty=c(1, 1, 1, 1), 
       lwd=c(2, 2, 5, 5))

